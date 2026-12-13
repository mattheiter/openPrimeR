#!/usr/bin/env python3
"""Prepare the OAS IGHV segments (build_oas_ighv.py output) for openPrimeR.

Input (same directory): oas_human_ighv_v_segments.fasta, oas_human_ighv_metadata.tsv
Output: oas_human_ighv_openprimer.fasta   header: ">ID family=IGHV3 gene=IGHV3-23 fr1_end=75"
        (openPrimeR's read_templates keeps the text before the first blank as ID and the whole line as annotation)
        oas_human_ighv_openprimer_summary.txt  counts per filter and per family

Steps
  leader   OAS regions start at FR1 (IMGT position 1), so the leader is absent by construction. This is checked:
           a segment that starts with ATG or whose first residue is not a known FR1 start (Q E D H R) is dropped.
  full     the segment must be a whole number of codons, start at FR1 position 1 (see above), end with the
           conserved Cys104 codon (TGT/TGC; end of FR3 in IMGT) and contain no stop codon.
  fr1_end  length of FR1 in nt (= its last position, FR1 starts at position 1), from the OAS fwr1 column;
           a segment with an FR1 shorter than 60 or longer than 90 nt is dropped (misannotated)
  family   from the OAS v_call (IGHV3-23*01 -> family IGHV3, gene IGHV3-23); 'unassigned' when v_call does not
           follow the IGHV<n>-<m> pattern (e.g. IGHV4/OR15-8).
Run: python3 -I prepare_openprimer_fasta.py
"""
import collections
import csv
import itertools
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
FASTA = os.path.join(HERE, 'oas_human_ighv_v_segments.fasta')
META = os.path.join(HERE, 'oas_human_ighv_metadata.tsv')
OUT = os.path.join(HERE, 'oas_human_ighv_openprimer.fasta')
SUMMARY = os.path.join(HERE, 'oas_human_ighv_openprimer_summary.txt')
FR1_START = set('QEDHR')
CYS = ('TGT', 'TGC')
CODE = dict(zip((''.join(c) for c in itertools.product('TCAG', repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def translate(s):
    return ''.join(CODE[s[i:i + 3]] for i in range(0, len(s), 3))


def read_fasta(path):
    seqs, key = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                key = line[1:]
                seqs[key] = ''
            elif line:
                seqs[key] += line.upper()
    return seqs


def annotate(v_call):
    m = re.match(r'(IGHV(\d+))-(\d+)', v_call)
    if not m:
        return 'unassigned', 'unassigned'
    gene = re.match(r'(IGHV\d+-\d+[A-Za-z0-9-]*)', v_call).group(1)
    return 'IGHV' + m.group(2), gene


def main():
    seqs = read_fasta(FASTA)
    with open(META, newline='') as f:
        meta = {r['id']: r for r in csv.DictReader(f, delimiter='\t')}
    drop, fam = collections.Counter(), collections.Counter()
    kept = []
    for sid, s in seqs.items():
        if sid not in meta:
            raise SystemExit('no metadata for ' + sid)
        if not re.fullmatch('[ACGT]+', s) or len(s) % 3:
            drop['not ACGT or not whole codons'] += 1
            continue
        p = translate(s)
        if s.startswith('ATG') or p[0] not in FR1_START:
            drop['no FR1 start (leader remnant or truncated 5\' end)'] += 1
        elif not 60 <= int(meta[sid]['fr1_length']) <= 90:
            drop['FR1 length outside 60-90 nt'] += 1
        elif '*' in p:
            drop['stop codon'] += 1
        elif s[-3:] not in CYS:
            drop['no Cys104 at the 3\' end (truncated or misaligned)'] += 1
        else:
            family, gene = annotate(meta[sid]['v_call'])
            fam[family] += 1
            kept.append((sid, family, gene, s, int(meta[sid]['fr1_length'])))
    with open(OUT, 'w') as f:
        for sid, family, gene, s, fr1 in kept:
            f.write('>%s family=%s gene=%s fr1_end=%d\n%s\n' % (sid, family, gene, fr1, s))
    lens = [len(k[3]) for k in kept]
    lines = ['input sequences: %d' % len(seqs), 'kept: %d' % len(kept)]
    lines += ['dropped (%s): %d' % kv for kv in sorted(drop.items())]
    lines += ['family %s: %d' % kv for kv in sorted(fam.items())]
    fr = collections.Counter(k[4] for k in kept)
    lines.append('FR1 length: ' + ', '.join('%d nt: %d' % kv for kv in sorted(fr.items())))
    lines.append('length range: %d-%d' % (min(lens), max(lens)))
    with open(SUMMARY, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
