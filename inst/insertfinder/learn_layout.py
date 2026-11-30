"""Train flank widths on a separate prefix, then apply them without alignment."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import re
import subprocess

CIGAR = re.compile(r'(?:(\d+)S)?(?:\d+[M=X])+(?:(\d+)S)?$')
MAX_FLANK = 24
MIN_INSERT = 16


def training_spans(reads, index, star, folder, threads):
    with (folder / 'training.fa').open('w') as out:
        for ident, (_, seq, _) in enumerate(reads):
            if len(seq) >= 18:
                out.write(f'>{ident}\n{seq}\n')
    command = [star, '--runThreadN', str(threads), '--genomeDir', str(index),
               '--readFilesIn', 'training.fa', '--alignEndsType', 'Local',
               '--alignIntronMax', '1', '--outFilterMultimapNmax', '30',
               '--outSAMmultNmax', '30', '--outFilterMismatchNmax', '2',
               '--outFilterMismatchNoverLmax', '.1', '--outFilterMatchNminOverLread', '0',
               '--outFilterScoreMinOverLread', '0', '--outFilterMatchNmin', '18',
               '--outFilterScoreMin', '16', '--seedSearchStartLmax', '18',
               '--outSAMtype', 'SAM', '--outSAMmode', 'NoQS', '--outSAMattributes', 'AS', 'NM',
               '--outFileNamePrefix', 'training_']
    with (folder / 'training.log').open('w+') as log:
        proc = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode:
            log.seek(0)
            raise RuntimeError(log.read().strip()[-2000:])
    best = {}
    path = folder / 'training_Aligned.out.sam'
    with path.open() as stream:
        for line in stream:
            if line.startswith('@'):
                continue
            name, flag, ref, _, _, cigar, _, _, _, seq, _, *aux = line.rstrip().split('\t')
            flag = int(flag)
            if flag & (4 | 2048) or (flag & 16 and not ref.startswith('genome_')):
                continue
            match = CIGAR.fullmatch(cigar)
            if not match:
                continue
            score = next(int(tag[5:]) for tag in aux if tag.startswith('AS:i:'))
            i = int(name)
            left, right = (int(x or 0) for x in match.groups())
            if flag & 16:
                left, right = right, left
            pair = (left, len(seq)-right)
            if i not in best or score > best[i][0]:
                best[i] = (score,{pair})
            elif score == best[i][0]:
                best[i][1].add(pair)
    path.unlink()
    return {i:next(iter(ends)) for i,(_,ends) in best.items() if len(ends) == 1}


@dataclass
class Flanks:
    front: int | None = None
    tail: int | None = None
    terminal: int | None = None


def supported_width(counts, previous, minimum, majority, margin):
    if not counts:
        return None
    width, count = counts.most_common(1)[0]
    total = sum(counts.values())
    if (total >= minimum and width != previous and count >= majority * total and
            count - counts[previous] >= margin * total):
        return width
    return None


def fit_flanks(reads, calls, layout, index, star, folder, threads=1, n=6000):
    """Learn a modal number of cycles before each independently localized junction."""
    training = reads[:n]
    if len(training) < 250:
        return Flanks(), {}
    spans = training_spans(training, index, star, folder, threads)
    old_front = int(layout.get('guarded_front', layout['front']))
    old_tail = int(layout.get('guarded_tail', layout['tail']))
    terminal = (layout.get('guarded_adapter') == '-' or
                ('guarded_adapter' not in layout and layout.get('pretrimmed') == '1'))
    poly = layout.get('poly_a') == '1' or re.fullmatch(
        r'A{8,}', layout.get('guarded_adapter', '')) is not None
    heads, tails, terminal_tails = Counter(), Counter(), Counter()
    for i,(s,e) in spans.items():
        _, seq, quality = training[i]
        if s <= MAX_FLANK and min(quality[s:s+3], default='!') >= '5':
            heads[s] += 1
        p = calls[i]
        if poly or p[5] in ('dimer','rejected') or e >= len(seq):
            continue
        if min(quality[e-2:e+1], default='!') < '5':
            continue
        if 0 <= p[4]-e <= MAX_FLANK:
            tails[p[4]-e] += 1
        if terminal and p[4] < 0 and e < len(seq):
            terminal_tails[min(MAX_FLANK+1,len(seq)-e)] += 1
    # Include reads that align through their final cycle as zero evidence for
    # a terminal cut. A truncated or coincidental alignment only broadens it.
    if terminal and not poly:
        terminal_tails[0] += sum(e == len(training[i][1]) and calls[i][4] < 0
                                 for i,(_,e) in spans.items())
    model = Flanks(
        front=supported_width(heads,old_front,200,.53,.11)
              if ',' not in layout.get('fixed5_words','') else None,
        tail=supported_width(tails,old_tail,160,.54,.15),
        terminal=supported_width(terminal_tails,old_tail,240,.65,.20) if terminal else None,
    )
    if model.terminal is not None and model.terminal > MAX_FLANK:
        model.terminal = None
    # A guard can anchor later than the native call for multiple barcode
    # patterns. A single pooled shift has no interpretation there.
    if ',' in layout.get('fixed3_words','') or layout.get('mixed') == '1':
        model.tail = None
    return model, dict(training_aligned=len(spans), heads=dict(heads), tails=dict(tails),
                       terminal_tails=dict(terminal_tails))


def apply_flanks(reads, calls, high5, model):
    result, upper5 = calls.copy(), high5.copy()
    for i,p in calls.items():
        start, end, lo, hi, anchor, status = p
        if start < 0 or status in ('dimer','rejected'):
            continue
        n = len(reads[i][1])
        s = model.front if model.front is not None else start
        insert_limit = end if end >= 0 else n
        if s != start and insert_limit - s < MIN_INSERT:
            s = start
        e = end
        if status == 'called':
            if anchor >= 0 and model.tail is not None:
                e = anchor - model.tail
            elif anchor < 0 and model.terminal is not None:
                e = n - model.terminal
        if e != end and e - s >= MIN_INSERT:
            lo = hi = e
        else:
            e = end
        result[i] = (s,e,lo,hi,anchor,status)
        if s != start:
            upper5[i] = max(s, high5.get(i,start)) if s < start else s
    return result, upper5
