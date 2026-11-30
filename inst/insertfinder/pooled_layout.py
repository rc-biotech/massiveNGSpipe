#!/usr/bin/env python3
"""Fit and apply the it11 pooled sequence layout."""
import csv
import gzip
import re
import subprocess
from collections import Counter
from itertools import islice

from learn_layout import MAX_FLANK
from resolve_bounds import read_fastq

PILOT = 6000
MIN_INSERT = 19
POLY = 'A' * 10
TERMINAL_A = re.compile(r'A{8,}$')
GEOMETRY = ('start', 'end', 'start_lo', 'start_hi', 'end_lo', 'end_hi', 'anchor')


def records(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as stream:
        while name := stream.readline():
            seq, plus, quality = stream.readline(), stream.readline(), stream.readline()
            if not name.startswith('@') or not plus.startswith('+') or len(seq.strip()) != len(quality.strip()):
                raise ValueError(f'Malformed FASTQ in {path}')
            yield name, seq, plus, quality


def descriptor(path):
    return dict(line.split('\t', 1) for line in path.read_text().splitlines())


def native_pilots(binary, path, work):
    pilots = []
    raw, layout = work / 'pilot.fastq', work / 'pilot.layout'
    stream = records(path)
    for _ in range(3):
        with raw.open('w') as out:
            n = 0
            for entry in islice(stream, PILOT):
                out.writelines(entry)
                n += 1
        if n != PILOT:
            break
        subprocess.run([binary, raw, str(PILOT), '1', layout],
                       stdout=subprocess.DEVNULL, check=True)
        pilots.append(descriptor(layout))
    return pilots


def is_poly(motif):
    return len(motif) >= 8 and set(motif) == {'A'}


def seed(motif):
    return POLY if is_poly(motif) else motif[:10] if len(motif) >= 10 else ''


def nominate(pilots, field):
    counts = Counter(field(row) for row in pilots)
    counts.pop(None, None)
    return next((value for value, n in counts.items() if n >= 2), None)


def across_runs(values):
    supported = set(value for value in values if value is not None)
    return next(iter(supported)) if len(supported) == 1 else None


def anchored(seq, motif):
    if not motif:
        return -1
    pos = seq.find(motif)
    if pos < 0 or seq.find(motif, pos+1) >= 0:
        return -1
    return pos


def has_poly(seq, adapters):
    if TERMINAL_A.search(seq):
        return True
    for adapter in adapters:
        pos = anchored(seq, adapter)
        if pos >= 8 and seq[pos-8:pos] == 'AAAAAAAA':
            return True
    return False


def votes(paths, motifs, poly_adapters):
    result = []
    for path in paths:
        counts = Counter()
        for _, raw, _, _ in records(path):
            seq = raw.strip().upper()
            counts['reads'] += 1
            for motif in motifs:
                observed = has_poly(seq, poly_adapters) if motif == POLY else anchored(seq, motif) >= MIN_INSERT
                counts[motif] += observed
        result.append(dict(counts))
    return result


def nominate_front(layout):
    if layout['mixed'] == '1' or ',' in layout['fixed5_words']:
        return None
    front = int(layout['front'])
    if 0 < front <= MAX_FLANK and (int(layout['random5']) or int(layout['fixed5_width']) or
                                   int(layout['nta5_fixed'])):
        return front
    return None


def nominate_tail(layout, motif):
    if not motif or motif == POLY or layout['mixed'] == '1' or ',' in layout['fixed3_words']:
        return None
    offset = layout['anchor'].find(motif)
    tail = int(layout['tail']) + offset
    return tail if offset >= 0 and 0 <= tail <= MAX_FLANK else None


def fit_sequence(paths, binary, old_adapter, work):
    pilots = [native_pilots(binary, path, work) for path in paths]
    old = seed(old_adapter)
    candidates = [nominate(windows, lambda row: (
        POLY if row['poly_a'] == '1' else seed(row['adapter']) or None)) for windows in pilots]
    candidate = across_runs(candidates)
    poly_adapters = {seed(row['adapter']) for windows in pilots for row in windows}
    poly_adapters.discard('')
    poly_adapters.discard(POLY)
    motifs = sorted({m for m in (candidate, old) if m})
    frequency = votes(paths, motifs, sorted(poly_adapters))
    replace = candidate and candidate != old and all(
        row[candidate] >= .50 * row['reads'] and
        row[candidate] - row.get(old, 0) >= .20 * row['reads'] and row['reads'] > 0
        for row in frequency)
    motif = candidate if replace else old
    front_conflict = any(row['mixed'] == '1' or ',' in row['fixed5_words']
                         for windows in pilots for row in windows)
    tail_conflict = any(row['mixed'] == '1' or ',' in row['fixed3_words']
                        for windows in pilots for row in windows)
    fronts = [nominate(windows, nominate_front) for windows in pilots]
    tails = [nominate(windows, lambda row: nominate_tail(row, motif)) for windows in pilots]
    # Keep the recipe's width when a newly proposed adapter lies in a different
    # coordinate convention and the offset did not replicate.
    tail = across_runs(tails) if not tail_conflict else None
    if replace and candidate != POLY and tail is None:
        replace = False
        motif = old
    front = across_runs(fronts) if not front_conflict else None
    return dict(front=front, tail=tail, adapter=candidate if replace else old_adapter,
                motif=motif)


def high_quality(q, start, end):
    return 0 <= start < end <= len(q) and min(q[start:end]) >= ':'


def apply_one(seq, quality, call, model):
    start, end, sl, sh, lo, hi, anchor = (int(call[k]) for k in GEOMETRY)
    status = call['status']
    if start < 0 or status in ('dimer', 'rejected'):
        return call
    changed = False
    front = model['front']
    if end >= 0 and front is not None and end-front >= MIN_INSERT:
        # Retain the previous credible upper alternatives at this junction.
        # Do not manufacture a left cut for an unobserved right junction.
        if start != front or front > sh:
            start, sl, sh = front, front, max(front, sh)
            changed = True
    if model['tail'] is not None and not is_poly(model['adapter']) and status != 'ambiguous':
        pos = anchored(seq, model['motif'])
        point = pos-model['tail']
        if point-start >= MIN_INSERT and high_quality(quality, point-1, pos+8):
            changed |= (end, anchor) != (point, pos)
            end = lo = hi = point
            anchor, status = pos, 'called'
    if changed:
        updated = (start, end, sl, min(sh, end-1), lo, hi, anchor)
        return call | dict(zip(GEOMETRY, updated)) | {'status': status}
    return call


def apply_stream(model, raw, calls, output):
    with calls.open() as source, output.open('w') as sink:
        table = csv.DictReader(source, delimiter='\t')
        writer = csv.DictWriter(sink, table.fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        reads = read_fastq(raw)
        for call in table:
            record = next(reads, None)
            if record is None or record[0] != call['id']:
                raise ValueError('FASTQ and calls differ in record order')
            _, seq, qual = record
            writer.writerow(apply_one(seq, qual, call, model))
