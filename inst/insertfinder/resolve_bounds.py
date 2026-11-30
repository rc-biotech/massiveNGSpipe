#!/usr/bin/env python3
"""Refine candidate insert intervals with an ungapped end-to-end STAR core."""
import argparse
import csv
import gzip
import itertools
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from learn_layout import Flanks, apply_flanks, fit_flanks

UNCLIPPED = re.compile(r'(?:\d+[M=X])+$')
BASES = 'ACGT'


def read_fastq(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as stream:
        for name, seq, plus, qual in zip(stream, stream, stream, stream, strict=True):
            yield name[1:].split()[0], seq.strip().upper(), qual.rstrip('\r\n')


def read_reference(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    result = {}
    with opener(path, 'rt') as stream:
        for header, lines in itertools.groupby(stream, key=lambda line: line.startswith('>')):
            if header:
                names = [line[1:].split()[0] for line in lines]
                if len(names) != 1 or names[0] in result:
                    raise ValueError('Reference FASTA identifiers must be unique')
                name = names[0]
            else:
                result[name] = ''.join(line.strip() for line in lines).upper().replace('U', 'T')
    return result


def core_hits(queries, index, star, folder, threads=1):
    if not queries:
        return {}
    ids = list(queries)
    with (folder / 'core.fa').open('w') as out:
        for i, sequence in enumerate(ids):
            out.write(f'>{i}\n{sequence}\n')
    command = [star, '--runThreadN', str(threads), '--genomeDir', str(index),
               '--readFilesIn', 'core.fa', '--alignEndsType', 'EndToEnd',
               '--alignIntronMax', '1', '--outFilterMultimapNmax', '24',
               '--outSAMmultNmax', '24', '--outFilterMismatchNmax', '2',
               '--outFilterMismatchNoverLmax', '.10', '--outFilterMatchNminOverLread', '0',
               '--outFilterScoreMinOverLread', '0', '--outFilterMatchNmin', '16',
               '--outFilterScoreMin', '14', '--seedSearchStartLmax', '18',
               '--outSAMtype', 'SAM', '--outSAMmode', 'NoQS', '--outSAMattributes', 'NH', 'AS', 'NM',
               '--outFileNamePrefix', 'core_']
    with (folder / 'star.stderr').open('w+') as log:
        run = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
        if run.returncode:
            log.seek(0)
            raise RuntimeError(log.read().strip()[-2000:])
    scores = {}
    placements = defaultdict(list)
    with (folder / 'core_Aligned.out.sam').open() as sam:
        for line in sam:
            if line.startswith('@'):
                continue
            ident, flag, ref, offset, _, cigar, _, _, _, seq, _, *tags = line.rstrip().split('\t')
            flag = int(flag)
            if flag & (4 | 2048):
                continue
            tags = {tag[:2]: int(tag[5:]) for tag in tags if tag[:5] in ('AS:i:', 'NM:i:')}
            score = tags['AS']
            query = ids[int(ident)]
            if score < scores.get(query, -1):
                continue
            if score > scores.get(query, -1):
                placements[query].clear()
                scores[query] = score
            # A competing reverse or gapped hit prevents narrowing.
            hit = None
            if not flag & 16 and UNCLIPPED.fullmatch(cigar) and len(seq) == len(query):
                hit = (ref, int(offset) - 1, tags['NM'])
            placements[query].append(hit)
    (folder / 'core_Aligned.out.sam').unlink()
    return placements


def narrow_start(read, start, high5, lo, sites, reference):
    """Use a base mismatch only when all best reference placements support it."""
    seq, quality = read[1:]
    if high5 <= start or lo - high5 < 18 or not sites or None in sites:
        return start
    starts = []
    for name, coordinate, mismatches in sites:
        ref = reference.get(name)
        if ref is None:
            raise ValueError(f'STAR reference {name} is absent from the supplied FASTA')
        first = start
        for i in range(high5 - 1, start - 1, -1):
            p = coordinate - high5 + i
            if (p < 0 or ref[p] not in BASES or seq[i] not in BASES or
                ord(quality[i]) - 33 < 25 or mismatches > 1):
                break
            if ref[p] != seq[i]:
                first = i + 1
                break
        starts.append(first)
    return min(starts)


SOFT_CLIPS = re.compile(r'(?:(\d+)S)?(?:\d+[M=X])+(?:(\d+)S)?$')


def poly_upper_bounds(queries, index, star, folder, threads):
    if not queries:
        return {}
    ids = list(dict.fromkeys(queries.values()))
    with (folder / 'poly.fa').open('w') as out:
        for i, seq in enumerate(ids):
            out.write(f'>{i}\n{seq}\n')
    command = [star, '--runThreadN', str(threads), '--genomeDir', str(index),
               '--readFilesIn', 'poly.fa', '--alignEndsType', 'Local', '--alignIntronMax', '1',
               '--outFilterMultimapNmax', '10', '--outFilterMismatchNmax', '3',
               '--outFilterMismatchNoverLmax', '.12', '--outFilterMatchNminOverLread', '0',
               '--outFilterScoreMinOverLread', '0', '--outFilterMatchNmin', '18',
               '--outFilterScoreMin', '15', '--seedSearchStartLmax', '22', '--outSAMtype', 'SAM',
               '--outSAMmode', 'NoQS', '--outSAMattributes', 'NH', 'AS', 'nM',
               '--outFileNamePrefix', 'poly_']
    with (folder / 'poly.log').open('w+') as log:
        run = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
        if run.returncode:
            log.seek(0)
            raise RuntimeError(log.read().strip()[-2000:])
    highest = {}
    bounds = defaultdict(set)
    path = folder / 'poly_Aligned.out.sam'
    with path.open() as stream:
        for line in stream:
            if line.startswith('@'):
                continue
            ident, flag, ref, pos, _, cigar, _, _, _, seq, _, *tags = line.rstrip().split('\t')
            flag = int(flag)
            if flag & (4 | 2048):
                continue
            shape = SOFT_CLIPS.fullmatch(cigar)
            score = next(int(t[5:]) for t in tags if t.startswith('AS:i:'))
            query = ids[int(ident)]
            best = highest.get(query, -1)
            if score < best:
                continue
            if score > best:
                bounds[query].clear()
                highest[query] = score
            if shape is None or flag & 16:
                bounds[query].add(None)
            else:
                bounds[query].add((int(shape[1] or 0), len(seq) - int(shape[2] or 0), ref, int(pos)-1))
    path.unlink()
    results = {}
    for i,query in queries.items():
        placements = bounds.get(query, ())
        if None in placements:
            continue
        ends = {(left,right) for left,right,_,_ in placements}
        if len(ends)==1 and next(iter(ends))[0]==0:
            results[i] = (next(iter(ends))[1], {(name,pos) for _,_,name,pos in placements})
    return results


def poly_templated_non_a(read, start, lo, upper, stop, placements, reference):
    """Keep a non-A cycle when the reference corroborates a bridged junction."""
    seq,quality = read[1:]
    for i in reversed(range(max(lo,start+2),min(upper,stop-3))):
        if seq[i] not in 'CGT' or quality[i] < ':' or seq[i+1:i+4] != 'AAA':
            continue
        offset = i-start
        if all(reference[name][pos+offset-2:pos+offset+1] == seq[i-2:i+1]
               for name,pos in placements):
            return i+1
    return lo


def recover_poly_lower(read, start, boundary, lo, hi, placements, reference):
    """Recover the start of a tail with a substitution ahead of its A run."""
    seq, quality = read[1:]
    if not (start + 18 <= boundary < lo <= boundary + 5 and hi - boundary >= 8):
        return None
    near = seq[boundary:min(hi,boundary+12)]
    if near.count('A') < len(near)-1 or min(quality[boundary-3:boundary+1]) < ':':
        return None
    offset = boundary-start
    for name, pos in placements:
        target = reference[name]
        cut = pos+offset
        if (cut >= len(target) or target[cut] not in BASES or target[cut] == seq[boundary] or
                target[cut-3:cut] != seq[boundary-3:boundary]):
            return None
    lower = boundary
    while lower > start+18 and lower > boundary-4 and seq[lower-1] == 'A':
        lower -= 1
    return lower


def estimate_tail_cap(result, certain, limit):
    # A sharply bounded tail-length distribution can exclude a small lower
    # segment of the interval. Learn the upper support on singleton reads.
    tails = Counter(anchor - lo for i, (_, _, lo, hi, anchor, _) in result.items()
                    if i < limit and i in certain and hi == lo and anchor > lo)
    n = sum(tails.values())
    if n < 500:
        return None
    count = 0
    cap = 0
    for width, frequency in sorted(tails.items()):
        count += frequency
        if count >= .997 * n:
            cap = width
            break
    if not cap or tails[cap] < max(15, .01*n) or n-count > .12*tails[cap]:
        return None
    return cap


def update_poly_points(reads, result, certain, stats, cap):
    if cap is None:
        return
    for i, (start, end, lo, hi, anchor, status) in result.items():
        if i not in certain or not lo < hi:
            continue
        # A filled read that ends in tail sequence imposes a lower limit on
        # the tail length even when no adapter bases have been observed.
        stop = anchor if anchor >= 0 else len(reads[i][1])
        if stop <= hi or (anchor < 0 and not reads[i][1].endswith('AAA')):
            continue
        inferred = stop - cap
        if end < inferred <= hi and inferred - lo <= 3:
            result[i] = (start, inferred, lo, hi, anchor, status)
            stats['end_point_shifted'] += 1


def geometry_priors(before, narrowed, certain, limit=12000):
    """Learn the insert and tail length profiles from informative molecules."""
    lengths, tails = Counter(), Counter()
    for i, (start, end, lo, hi, anchor, status) in narrowed.items():
        if i >= limit or start < 0:
            continue
        stable_poly = i in certain and lo == hi
        if (status == 'called' and 18 <= end - start <= 90) or stable_poly:
            lengths[end-start] += 1
        if stable_poly and anchor == before[i][3] and 0 < anchor-end <= 100:
            tails[anchor-end] += 1
    return lengths, tails


def smoothed(distribution, width):
    return 2 * distribution[width] + distribution[width-1] + distribution[width+1] + 4


def choose_poly_points(before, result, certain, lengths, tails, stats):
    use_insert = sum(lengths.values()) >= 300
    use_tail = sum(tails.values()) >= 300
    if not use_insert and not use_tail:
        return
    for i in certain:
        start, end, lo, hi, anchor, status = result[i]
        if start < 0 or not lo <= end <= hi or hi == lo:
            continue
        anchored_tail = use_tail and anchor == before[i][3] and anchor > hi
        if not anchored_tail:
            continue

        def weight(point):
            insert = smoothed(lengths,point-start) if use_insert else 1
            width = anchor-point
            # Preserve the sharp edges of the observed tail distribution.
            tail = 3 * tails[width] + tails[width-1] + tails[width+1] + 2
            # A library length mode alone is weak evidence for retaining a
            # base from a homopolymer. Demand stronger support for each A.
            return insert * tail * .18 ** (point-end)
        best = max(range(end,hi+1),key=lambda point:(weight(point),-point))
        if best != end and weight(best) >= 1.35 * weight(end):
            result[i] = (start,best,lo,hi,anchor,status)
            stats['posterior_end_shifted'] += 1


def estimate_start_prior(reads, before, result, queries, limit):
    """Estimate addition odds and recurrence counts on the library prefix."""
    training = [i for i in queries if i < limit]
    rate = (sum(result[i][0] > before[i][0] for i in training) + 1) / max(1, min(limit,len(before)))
    # Match-based observations hide a share of additions. Give their
    # competing point enough weight to exploit a sharp length or recurrence
    # signal while preserving the wider start interval.
    detected_rate = 1.35 * rate
    odds = min(.8, 2.4 * detected_rate / max(.05, 1 - detected_rate))
    tagged = Counter()
    for i,(start,end,lo,hi,anchor,status) in before.items():
        if i >= limit:
            break
        if status == 'called' and end-start >= 18:
            tagged[reads[i][1][start:end]] += 1
    return odds, tagged


def choose_start_points(reads, before, result, high5, queries, hits, lengths, stats,
                        start_lows, prior):
    """Favor an allowed addition when its library geometry outweighs a match."""
    odds, tagged = prior
    if sum(lengths.values()) < 300 or odds < .025:
        return
    for i,query in queries.items():
        start,end,lo,hi,anchor,status = result[i]
        upper = high5[i]
        sites = hits.get(query)
        if (start != before[i][0] or not start < upper <= start+3 or not sites or None in sites or
                max(hit[2] for hit in sites) > 1 or end < upper+18 or
                reads[i][2][start] < ':'):
            continue
        tagged_insert = reads[i][1][start:end]
        # For a homopolymer addition test each allowed width. At a
        # templated base favor the longest recurring insert unless the
        # shorter form has substantially better support in the prefix.
        winner = start
        weight = 1.
        for candidate in range(start+1, upper+1):
            trim = candidate-start
            shorter = tagged_insert[trim:]
            if len(shorter) < 18 or min(reads[i][2][start:candidate]) < ':':
                continue
            prior = odds ** trim
            recurrence = (prior * tagged[shorter] / (.80*(tagged[tagged_insert]+2))
                          if status == 'called' and tagged[shorter] >= 8 else 0.)
            geometric = prior * smoothed(lengths,end-candidate) / (1.25*smoothed(lengths,end-start))
            support = max(recurrence, geometric)
            if support > weight:
                winner, weight = candidate, support
        if winner > start:
            result[i] = (winner,end,lo,hi,anchor,status)
            stats['posterior_start_shifted'] += 1
            if start_lows is not None:
                start_lows[i] = start


def refine(reads, calls, high5, index, star, reference, folder, threads=1,
           start_lows=None, point_training=6000, point_model=None):
    queries = {}
    poly, poly_starts = {}, {}
    for i, (start, end, lo, hi, _, status) in calls.items():
        start = start_lows.get(i, start) if start_lows is not None else start
        upper = high5.get(i, start)
        if start >= 0 and end >= 0 and 0 <= upper <= lo - 18 and upper > start:
            queries[i] = reads[i][1][upper:lo]
        if status == 'ambiguous' and lo - start >= 18 and hi > lo:
            # Exclude a candidate untemplated prefix from the independent
            # right-boundary query when at least 18 stable insert bases remain.
            poly_start = upper if start < upper <= lo - 18 else start
            poly_starts[i] = poly_start
            poly[i] = reads[i][1][poly_start:min(hi, lo + 8)]
    hits = core_hits(dict.fromkeys(queries.values()), index, star, folder, threads)
    bounds = poly_upper_bounds(poly, index, star, folder, threads)
    result, out_high5 = calls.copy(), high5.copy()
    stats = Counter(queries=len(queries), core_mapped=sum(bool(hits.get(q)) for q in queries.values()),
                    poly_queries=len(poly), poly_mapped=len(bounds))
    certain = set()
    for i in queries.keys() | bounds.keys():
        p = calls[i]
        start, end, lo, hi, anchor, status = p
        if i in queries:
            lower = start_lows.get(i, start) if start_lows is not None else start
            confirmed = narrow_start(reads[i], lower, high5[i], lo, hits.get(queries[i]), reference)
            start = max(start, confirmed)
            if start_lows is not None:
                start_lows[i] = confirmed
            stats['start_shifted'] += start > p[0]
        if i in bounds:
            bound, placements = bounds[i]
            poly_start = poly_starts[i]
            upper = bound + poly_start
            recovered = recover_poly_lower(reads[i], poly_start, upper, lo, hi, placements, reference)
            if recovered is not None:
                end = lo = recovered
                stats['poly_early_tail_recovered'] += 1
            elif lo <= upper <= hi and not (upper == lo + 8 and upper < hi):
                certain.add(i)
                anchored_end = poly_templated_non_a(reads[i],poly_start,lo,upper,hi,placements,reference)
                if anchored_end > end:
                    end = anchored_end
                    stats['poly_non_a_shifted'] += 1
                stats['end_narrowed'] += upper < hi
                hi = upper
                if end > hi:
                    end = lo
        result[i] = (start, end, lo, hi, anchor, status)
    if point_model is None:
        point_model = {}
    if not point_model:
        point_model.update(geometry=geometry_priors(calls,result,certain,point_training),
                           tail_cap=estimate_tail_cap(result,certain,point_training),
                           start_prior=estimate_start_prior(reads,calls,result,queries,point_training))
    learned = point_model['geometry']
    update_poly_points(reads,result,certain,stats,point_model['tail_cap'])
    choose_poly_points(calls,result,certain,*learned,stats)
    choose_start_points(reads,calls,result,high5,queries,hits,learned[0],stats,
                        start_lows,point_model['start_prior'])
    return result, out_high5, stats


def supported_candidates(counts):
    total = sum(counts.values())
    return {int(width) for width, n in counts.items() if n >= max(35, .10*total)}


def junction_placement(read, placement, reference, left, right):
    name, coordinate, mismatches = placement
    target = reference[name]
    offset = coordinate-left
    seq, qual = read[1:]

    def matches(i):
        p = offset+i
        if not 0 <= p < len(target) or qual[i] < ':' or seq[i] not in BASES or target[p] not in BASES:
            return None
        return seq[i] == target[p]

    start, end = left, right
    while start > 0 and matches(start-1) is True:
        start -= 1
    while end < len(seq) and matches(end) is True:
        end += 1
    return start,end,matches


def short_anchor_candidates(seq, motif, front, widths):
    """Enumerate only terminal adapter prefixes and calibrated flank widths."""
    return {(len(seq)-overlap-width, len(seq)-overlap)
            for overlap in range(1, min(7,len(motif),len(seq)-front-18)+1)
            if seq.endswith(motif[:overlap])
            for width in widths if len(seq)-overlap-width-front >= 18}


def rescue_junctions(reads, calls, high5, calibration, index, star, reference, folder,
                     threads=1, layout=None):
    """Repair a contradicted end when an independent insert core fixes the locus."""
    result, upper5 = calls.copy(), high5.copy()
    front = supported_candidates(calibration.get('heads',{}))
    tail = supported_candidates(calibration.get('tails',{}))
    terminal = supported_candidates(calibration.get('terminal_tails',{}))
    queries, coordinates, short, open_right = {}, {}, {}, {}
    layout = layout or {}
    motif = layout.get('guarded_adapter','')
    if not motif or motif == '-':
        motif = layout.get('anchor','')
    if (layout.get('poly_a') == '1' or layout.get('mixed') == '1' or
            not motif or set(motif) == {'A'}):
        motif = ''
    for i, (start,end,lo,hi,anchor,status) in calls.items():
        if status == 'right_unknown' and start >= 0:
            seq = reads[i][1]
            candidates = short_anchor_candidates(seq,motif,start,tail) if motif and tail else set()
            heads = {k for k in front if start < k <= start + 5}
            if start < high5.get(i, start) <= start + 3:
                heads.update(range(start + 1, high5[i] + 1))
            left = max(heads, default=start)
            if candidates:
                right = min(e for e,_ in candidates)
                if right-left >= 18:
                    short[i] = (left,right,candidates)
                    queries[i] = seq[left:right]
            elif heads:
                right = min(len(seq), left + 24)
                if right-left >= 18:
                    open_right[i] = (left,right)
                    queries[i] = seq[left:right]
            continue
        if status != 'called' or end-start < 19:
            continue
        right_origin = anchor if anchor >= 0 else len(reads[i][1])
        widths = tail if anchor >= 0 else terminal
        heads = {k for k in front if start-5 <= k <= start+5} | {start}
        ends = {right_origin-k for k in widths if abs(right_origin-k-end)<=5} | {end}
        left, right = max(heads), min(ends)
        if (left == min(heads) and right == max(ends)) or right-left < 18:
            continue
        queries[i] = reads[i][1][left:right]
        coordinates[i] = (left,right,heads,ends)
    sites = core_hits(dict.fromkeys(queries.values()),index,star,folder,threads)
    stats = Counter(junction_queries=len(queries))
    for i,query in queries.items():
        placements = sites.get(query)
        if not placements or None in placements or any(p[2] for p in placements):
            continue
        start,end,lo,hi,anchor,status = calls[i]
        if status == 'right_unknown':
            left,right = short[i][:2] if i in short else open_right[i]
            boundaries = [junction_placement(reads[i], hit, reference, left, right)
                          for hit in placements]
            starts = {s for s,_,matches in boundaries if start < s <= left and
                      matches(s-1) is False}
            if len(starts) == 1 and all(s in starts for s,_,_ in boundaries):
                start = starts.pop()
                upper5[i] = start
                result[i] = (start,end,lo,hi,anchor,status)
                stats['unresolved_start_shifted'] += 1
            if i not in short:
                continue
            candidates = short[i][2]
            agreed = set()
            for _, boundary, matches in boundaries:
                supported = {(e,a) for e,a in candidates if e == boundary and e-start >= 18 and
                             matches(e) is False and
                             (len(reads[i][1])-a >= 3 or
                              sum(matches(k) is False for k in range(e,min(e+3,len(reads[i][1])))) >= 2)}
                if len(supported) != 1:
                    break
                agreed.update(supported)
            else:
                if len(agreed) == 1:
                    e,a = agreed.pop()
                    result[i] = (start,e,e,e,a,'called')
                    stats['short_terminal_adapter_rescued'] += 1
            continue
        left,right,heads,ends = coordinates[i]
        proposed = set()
        read = reads[i]
        for placement in placements:
            s,e,matches = junction_placement(read,placement,reference,left,right)
            # Require a directly observed boundary. One matching extra base
            # also fits a coincidentally templated technical cycle.
            if (s not in heads or s == start-1 or (s > 0 and matches(s-1) is not False) or
                    (s > start and sum(matches(k) is False for k in range(start,s)) == 0)):
                s = start
            if (e not in ends or e == end+1 or e == len(read[1]) or matches(e) is not False or
                    (e < end and sum(matches(k) is False for k in range(e,end)) == 0)):
                e = end
            proposed.add((s,e))
        if len(proposed) != 1:
            continue
        s,e = next(iter(proposed))
        if e-s < 18:
            continue
        result[i] = (s,e,e,e,anchor,status)
        if s != start:
            upper5[i] = s
            stats['junction_start_shifted'] += 1
        if e != end:
            stats['junction_end_shifted'] += 1
    return result,upper5,stats


def stream_refine(raw, calls_path, output, index, fasta, star, threads, layout_path, mode, learn_reads):
    reference = read_reference(fasta) if mode != 'learn' else None
    layout = dict(line.split('\t',1) for line in layout_path.read_text().splitlines())
    model, diagnostics, point_model = None, {}, {}
    with (Path(calls_path).open() as file,
          Path(output).open('w') as out,
          tempfile.TemporaryDirectory(dir=Path(output).resolve().parent,
                                      prefix='.insert_reference_') as work):
        table = csv.DictReader(file, delimiter='\t')
        writer = csv.DictWriter(out, table.fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        raw_iter = read_fastq(raw)
        # Keep the calibration prefix together even when it exceeds the normal
        # streaming batch. Subsequent batches reuse its parameters.
        batch_size = max(100000, learn_reads)
        while batch := list(itertools.islice(table, batch_size)):
            batch_size = 100000
            reads = list(itertools.islice(raw_iter, len(batch)))
            if len(reads) != len(batch) or any(r[0] != row['id'] for r, row in zip(reads, batch)):
                raise ValueError('FASTQ and calls differ in record order')
            calls, high5, start_lows = {}, {}, {}
            for i, row in enumerate(batch):
                calls[i] = tuple(int(row[k]) for k in ('start','end','end_lo','end_hi','anchor')) + (row['status'],)
                high5[i] = int(row['start_hi'])
                start_lows[i] = int(row.get('start_lo', row['start']))
            if model is None:
                model = Flanks()
                if mode in ('learn','both','intervals'):
                    model, diagnostics = fit_flanks(reads,calls,layout,index,star,Path(work),threads,n=learn_reads)
                    with layout_path.open('a') as report:
                        for key in ('front','tail','terminal'):
                            width = getattr(model,key)
                            report.write(f'learned_{key}\t{width if width is not None else ""}\n')
                        report.write(f'layout_training_aligned\t{diagnostics.get("training_aligned",0)}\n')
            updated, highs = apply_flanks(reads,calls,high5,model)
            for i, updated_call in updated.items():
                if updated_call[0] != calls[i][0]:
                    start_lows[i] = updated_call[0]
            if mode in ('refine','both','intervals'):
                updated, highs, _ = refine(reads,updated,highs,index,star,reference,Path(work),
                                            threads,start_lows,learn_reads,point_model)
            if mode == 'both':
                before = updated
                updated, highs, _ = rescue_junctions(reads,updated,highs,diagnostics,index,star,
                                                      reference,Path(work),threads,layout)
                start_lows = {i:s for i,s in start_lows.items() if before[i][0] == updated[i][0]}
            for i, row in enumerate(batch):
                row.update(zip(('start','end','end_lo','end_hi','anchor','status'), updated[i]))
                row['start_lo'] = start_lows.get(i,updated[i][0])
                row['start_hi'] = highs[i]
                writer.writerow(row)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('raw', type=Path)
    ap.add_argument('calls', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('index', type=Path)
    ap.add_argument('fasta', type=Path)
    ap.add_argument('star')
    ap.add_argument('threads', type=int)
    ap.add_argument('layout', type=Path)
    ap.add_argument('mode', choices=('refine','learn','both','intervals'))
    ap.add_argument('learn_reads', type=int)
    args = ap.parse_args()
    stream_refine(args.raw, args.calls, args.output, args.index.resolve(),
                  args.fasta, args.star, args.threads, args.layout, args.mode, args.learn_reads)


if __name__ == '__main__':
    main()
