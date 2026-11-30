#!/usr/bin/env python3
"""Run the insert finder gates and record the selected method."""
import argparse
import csv
import subprocess
from collections import Counter
from math import ceil, floor
from pathlib import Path
from tempfile import TemporaryDirectory

from pooled_layout import apply_stream, descriptor, fit_sequence
from resolve_bounds import stream_refine


def quantile(histogram, q):
    n = sum(histogram.values())
    if not n:
        return None
    rank = (n - 1) * q
    lower = None
    cumulative = 0
    for width, count in sorted(histogram.items()):
        cumulative += count
        if lower is None and cumulative > floor(rank):
            lower = width
        if cumulative > ceil(rank):
            return lower + (width - lower) * (rank % 1)


def summarize(calls, min_insert, output=None):
    widths, lengths, status = Counter(), Counter(), Counter()
    ambiguous = 0
    with calls.open() as source:
        rows = csv.DictReader(source, delimiter='\t')
        if output is not None:
            writer = csv.DictWriter(output, [key for key in rows.fieldnames if key != 'keep'] + ['keep'], delimiter='\t',
                                    lineterminator='\n')
            writer.writeheader()
        for row in rows:
            start, end = int(row['start']), int(row['end'])
            valid = row['status'] in ('called', 'ambiguous') and 0 <= start < end
            width = end - start
            status[row['status']] += 1
            lengths[int(row['raw_length'])] += 1
            if valid:
                widths[width] += 1
                ambiguous += int(row['start_lo']) < int(row['start_hi'])
            if output is not None:
                writer.writerow(row | {'keep': int(valid and width >= min_insert)})
    n = sum(widths.values())
    def share(count):
        return count / n if n else None

    return dict(reads=sum(status.values()), called=n, amb5=share(ambiguous),
                median=quantile(widths, .5),
                mean=share(sum(w * count for w, count in widths.items())),
                iqr=quantile(widths, .75) - quantile(widths, .25) if n else None,
                short_lt20=share(sum(count for w, count in widths.items() if w < 20)),
                long_gt40=share(sum(count for w, count in widths.items() if w > 40)),
                raw_median=quantile(lengths, .5), dimer=status['dimer'],
                kept=sum(count for w, count in widths.items() if w >= min_insert))


def pool_decision(seq_median, pooled_median, same_adapter, min_drop):
    if seq_median is None or pooled_median is None:
        return 'sequence'
    if pooled_median > seq_median:
        return 'refine'
    if same_adapter and seq_median - pooled_median >= min_drop:
        return 'pool'
    return 'sequence'


def pool_calls(raw, calls, layout, binary, sample_reads, limit, work, calibration=None):
    info = descriptor(layout)
    adapter = info.get('guarded_adapter', 'AAAAAAAAAA' if info['poly_a'] == '1'
                       else info['adapter'])
    model = fit_sequence([calibration or raw], binary, adapter, work)
    same_adapter = model['adapter'] == adapter
    donor = calls
    if not same_adapter:
        donor = work / 'donor.tsv'
        with donor.open('w') as out:
            subprocess.run([binary, raw, str(sample_reads), str(limit), work / 'donor.layout',
                            model['adapter'] or '-', info.get('guarded_front', '0'),
                            info.get('guarded_tail', '0')], stdout=out, check=True)
    pooled = work / 'pooled.tsv'
    apply_stream(model, raw, donor, pooled)
    return pooled, same_adapter, model


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('raw', 'sequence', 'layout', 'output', 'binary'):
        cli.add_argument(key, type=Path)
    cli.add_argument('--sample', type=int, required=True)
    cli.add_argument('--limit', type=int, required=True)
    cli.add_argument('--amb5', type=float, required=True)
    cli.add_argument('--pool', action='store_true')
    cli.add_argument('--drop', type=float, required=True)
    cli.add_argument('--min-insert', type=int, required=True)
    cli.add_argument('--reference', type=Path)
    cli.add_argument('--fasta', type=Path)
    cli.add_argument('--star')
    cli.add_argument('--threads', type=int, default=1)
    cli.add_argument('--learn', type=int, default=6000)
    cli.add_argument('--mode', default='intervals')
    args = cli.parse_args()
    with TemporaryDirectory(dir=args.output.resolve().parent, prefix='.insert_policy_') as tmp:
        work = Path(tmp)
        seq = summarize(args.sequence, args.min_insert)
        method, reason, selected = 'sequence', 'sequence', args.sequence
        pooled_stats = {}
        if args.reference and seq['amb5'] is not None and seq['amb5'] >= args.amb5:
            method, reason = 'refine', 'amb5'
        elif args.pool:
            pooled, same_adapter, _ = pool_calls(args.raw, args.sequence, args.layout,
                                                args.binary, args.sample, args.limit, work)
            pooled_stats = summarize(pooled, args.min_insert)
            pooled_stats['adapter_unchanged'] = int(same_adapter)
            method = pool_decision(seq['median'], pooled_stats['median'], same_adapter, args.drop)
            reason = {'sequence': 'pool_rejected', 'pool': 'pool_accepted',
                      'refine': 'pool_median_rise'}[method]
            if method == 'pool':
                selected = pooled
        if method == 'refine':
            if args.reference:
                selected = work / 'refined.tsv'
                stream_refine(args.raw, args.sequence, selected, args.reference, args.fasta,
                              args.star, args.threads, args.layout, args.mode, args.learn)
            else:
                method, reason = 'sequence', 'pool_median_rise_no_reference'
        if method == 'sequence':
            args.sequence.rename(args.output)
            final = seq
        else:
            with args.output.open('w') as out:
                final = summarize(selected, args.min_insert, out)
        rising = (method == 'refine' and seq['median'] is not None and
                  final['median'] is not None and final['median'] > seq['median'])
        with args.layout.open('a') as report:
            for prefix, stats in [('seq', seq), ('pooled', pooled_stats), ('selected', final),
                                  ('insert', dict(method=method, reason=reason,
                                                  refinement_median_rise=int(rising)))]:
                for key, value in stats.items():
                    report.write(f'{prefix}_{key}\t{"" if value is None else value}\n')


if __name__ == '__main__':
    main()
