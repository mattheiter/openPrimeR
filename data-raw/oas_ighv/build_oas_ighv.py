#!/usr/bin/env python3
"""Build a set of human IGHV V segments (FR1 to FR3) from OAS (unpaired, heavy chain) for primer design benchmarks.

Stages (all run by default, each can be run alone: `build_oas_ighv.py select|stream|sample`):
  select  choose data units (files) of the accepted studies         -> selected_files.tsv
  stream  stream the selected files, filter, trim the V segment      -> work/filtered_segments.tsv.gz, work/filter_counts.json
  sample  de-duplicate, sample with caps and family targets, write   -> oas_human_ighv_v_segments.fasta, oas_human_ighv_metadata.tsv

Inputs (same directory): oas_human_heavy_unpaired_table.tsv (data units of the OAS search result),
oas_human_heavy_unpaired_bulk_download.sh (URLs), study_decisions.tsv (decision column: accept/reject).
Only filtered rows are stored; the raw data are never written to disk. Run with a time and memory limit, e.g.
  ( ulimit -v 8000000; timeout 3600 python3 -I build_oas_ighv.py )
"""
import collections
import csv
import gzip
import io
import json
import os
import random
import re
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, 'work')
SEED = 42
USER_AGENT = 'openPrimeR-benchmark-research'
BASE = 'https://opig.stats.ox.ac.uk/webapps/ngsdb/unpaired/'
WORKERS = 4                # parallel downloads (each worker pauses PAUSE seconds between its files)
PAUSE = 1.0               # seconds between files of one worker
MAX_ROWS_PER_FILE = 20000  # rows read from the start of each file; the connection is closed afterwards
FILES_PER_STUDY = 24       # target number of files per accepted study
MIN_UNIQUE = 2000          # data units with fewer unique sequences are not used
N_SAMPLE = 20000
STUDY_CAP = 0.10           # max share of the sample per study (relaxed automatically when fewer studies exist)
DONOR_CAP = 0.02           # max share of the sample per donor (study + subject)
FAMILY_MAX = 0.35
# natural human IGHV family proportions of expressed repertoires (approximate, from the literature; used only
# to shape the targets): flattened by the square root
NATURAL = {'IGHV1': 0.20, 'IGHV2': 0.03, 'IGHV3': 0.45, 'IGHV4': 0.25, 'IGHV5': 0.04, 'IGHV6': 0.01, 'IGHV7': 0.005}
REGIONS = ['fwr1', 'cdr1', 'fwr2', 'cdr2', 'fwr3']
KEEP_ISO = {'IGHA', 'IGHG', 'IGHM', 'IGHD', 'IGHE', 'Bulk'}


def read_tsv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def accepted_studies():
    return [r['study'] for r in read_tsv(os.path.join(HERE, 'study_decisions.tsv')) if r['decision'] == 'accept']


def study_groups():
    """study -> paper group (data units of one paper count as one study for the caps)."""
    return {r['study']: r['study_group'] for r in read_tsv(os.path.join(HERE, 'study_decisions.tsv'))}


def donor_id(study, subject):
    """Donor key within a paper: replicate/library suffixes of the OAS subject name are removed."""
    if study == 'Chen_2020':
        return re.sub(r'_replicate-\d+$', '', subject)          # AM1_replicate-2 -> AM1
    if study == 'Waltari_2018':
        m = re.match(r'Subject-([A-Z]+\d+)', subject)           # BD1a, BD1h, BD1 -> BD1 (suffix = primer/library)
        return m.group(1) if m else subject
    return subject


def excluded_subjects():
    """study<TAB>subject pairs that are not human donors (e.g. humanized mice), from study_decisions notes."""
    path = os.path.join(HERE, 'excluded_subjects.tsv')
    if not os.path.exists(path):
        return set()
    return {(r['study'], r['subject']) for r in read_tsv(path)}


# ---------------------------------------------------------------- select
def select():
    rng = random.Random(SEED)
    acc = accepted_studies()
    ex = excluded_subjects()
    table = read_tsv(os.path.join(HERE, 'oas_human_heavy_unpaired_table.tsv'))
    out = []
    for study in acc:
        units = [r for r in table if r['study'] == study and int(r['n_unique'].replace(',', '')) >= MIN_UNIQUE
                 and (study, r['subject']) not in ex and '+' not in r['subject']]  # '+' = pooled donors
        # prefer non-Bulk isotypes (Bulk = isotype not determined) but keep them when nothing else exists
        by_subj = collections.defaultdict(list)
        for r in units:
            by_subj[donor_id(study, r['subject'])].append(r)
        subjects = sorted(by_subj)
        rng.shuffle(subjects)
        used_iso = collections.defaultdict(collections.Counter)
        chosen = []
        # round robin over subjects; within a subject take the isotype used least so far in the study
        pools = {s: sorted(by_subj[s], key=lambda r: r['unit']) for s in subjects}
        for s in subjects:
            rng.shuffle(pools[s])
        while len(chosen) < FILES_PER_STUDY and any(pools.values()):
            for s in subjects:
                if len(chosen) >= FILES_PER_STUDY:
                    break
                if not pools[s]:
                    continue
                pools[s].sort(key=lambda r: used_iso[study][r['isotype']])
                r = pools[s].pop(0)
                used_iso[study][r['isotype']] += 1
                chosen.append(r)
        out.extend(chosen)
        print('select', study, len(chosen), 'files,', len({r['subject'] for r in chosen}), 'subjects',
              dict(used_iso[study]))
    with open(os.path.join(HERE, 'selected_files.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['unit', 'study', 'n_unique', 'isotype', 'disease', 'vaccine', 'subject', 'age'])
        for r in out:
            w.writerow([r['unit'], r['study'], r['n_unique'], r['isotype'], r['disease'], r['vaccine'],
                        r['subject'], r['age']])
    return out


# ---------------------------------------------------------------- stream
FILTERS = ['rows_read', 'productive', 'vj_in_frame', 'no_stop_codon', 'is_IGHV_heavy', 'v_germline_start_1',
           'regions_present', 'regions_ACGT_only', 'segment_length_ok']


def is_acgt(s):
    return len(s) > 0 and not set(s) - set('ACGT')


def process_row(x, c):
    """Apply the filters in order; return the record or None. c counts the rows that survive each filter."""
    c['rows_read'] += 1
    if x.get('productive') != 'T':
        return None
    c['productive'] += 1
    if x.get('vj_in_frame') != 'T':
        return None
    c['vj_in_frame'] += 1
    if x.get('stop_codon') != 'F':
        return None
    c['no_stop_codon'] += 1
    v = x.get('v_call', '')
    if x.get('locus') not in ('H', 'IGH') or not v.startswith('IGHV'):
        return None
    c['is_IGHV_heavy'] += 1
    try:
        if float(x['v_germline_start']) != 1.0:
            return None
    except (KeyError, ValueError):
        return None
    c['v_germline_start_1'] += 1
    reg = [x.get(k, '') for k in REGIONS]
    if any(r.strip() == '' for r in reg):
        return None
    c['regions_present'] += 1
    seg = ''.join(reg).upper()
    if not all(is_acgt(r.upper()) for r in reg):  # N, gaps '-' '.' or other characters
        return None
    c['regions_ACGT_only'] += 1
    # the region columns must be the contiguous stretch of the read from FR1 start to FR3 end
    if len(seg) % 3 != 0 or len(seg) < 200 or len(seg) > 320:
        return None
    c['segment_length_ok'] += 1
    try:
        ident = float(x['v_identity'])
    except (KeyError, ValueError):
        ident = float('nan')
    try:
        red = int(float(x.get('Redundancy', 1)))
    except ValueError:
        red = 1
    return seg, v, ident, red, len(reg[0].strip())


def open_stream(url):
    req = urllib.request.Request(url, headers={'User-Agent': USER_AGENT})
    return urllib.request.urlopen(req, timeout=120)


def stream_file(row, counts):
    """Read one file; return (counter, list of output lines)."""
    lines = []
    url = BASE + row['unit']
    c = collections.Counter()
    resp = open_stream(url)
    try:
        gz = gzip.GzipFile(fileobj=resp)
        text = io.TextIOWrapper(gz, encoding='utf-8', newline='')
        meta_line = text.readline()
        meta = json.loads(csv.reader([meta_line]).__next__()[0]) if meta_line.startswith('"{') else json.loads(meta_line)
        meta = {k: str(v).replace('\t', ' ') for k, v in meta.items()}
        rd = csv.DictReader(text)
        n_bytes_rows = 0
        for x in rd:
            if n_bytes_rows >= MAX_ROWS_PER_FILE:
                break
            n_bytes_rows += 1
            rec = process_row(x, c)
            if rec is None:
                continue
            seg, v, ident, red, fr1 = rec
            lines.append('\t'.join([seg, v, '%.3f' % ident, str(red), row['study'], meta.get('Subject', ''),
                                 meta.get('Run', ''), row['unit'].split('/')[-1], meta.get('Isotype', ''),
                                 meta.get('Disease', ''), meta.get('Vaccine', ''), meta.get('BSource', ''),
                                 meta.get('BType', ''), str(fr1)]) + '\n')
    finally:
        resp.close()
    counts[row['unit']] = dict(c)
    counts[row['unit']]['study'] = row['study']
    counts[row['unit']]['meta'] = {k: meta.get(k) for k in ('Run', 'Subject', 'Isotype', 'Disease', 'Vaccine',
                                                           'BSource', 'BType', 'Unique sequences',
                                                           'Total sequences')}
    return c, lines


def fetch_one(r, counts):
    for attempt in range(3):
        try:
            t0 = time.time()
            c, lines = stream_file(r, counts)
            time.sleep(PAUSE)
            return r, c, lines, time.time() - t0
        except Exception as e:  # network trouble: report, retry, then stop
            print('error', r['unit'], repr(e), file=sys.stderr)
            time.sleep(10)
    raise RuntimeError('download failed for ' + r['unit'])


def stream():
    os.makedirs(WORK, exist_ok=True)
    rows = read_tsv(os.path.join(HERE, 'selected_files.tsv'))
    counts = {}
    with gzip.open(os.path.join(WORK, 'filtered_segments.tsv.gz'), 'wt') as out, \
            ThreadPoolExecutor(max_workers=WORKERS) as ex:
        # map() yields in input order, so the output does not depend on the download timing
        for i, (r, c, lines, dt) in enumerate(ex.map(lambda r: fetch_one(r, counts), rows)):
            out.writelines(lines)
            print('%d/%d %s rows=%d kept=%d %.1fs' % (i + 1, len(rows), r['unit'], c['rows_read'],
                                                      c['segment_length_ok'], dt), flush=True)
    with open(os.path.join(WORK, 'filter_counts.json'), 'w') as f:
        json.dump({r['unit']: counts[r['unit']] for r in rows}, f, indent=1)


# ---------------------------------------------------------------- sample
def family(v):
    m = re.match(r'IGHV(\d+)', v)
    return 'IGHV' + m.group(1) if m else 'other'


def gene(v):
    return v.split('*')[0]


def family_targets(pool_fams, n):
    w = {f: NATURAL.get(f, 0.0) ** 0.5 for f in pool_fams}
    tot = sum(w.values())
    sh = {f: w[f] / tot for f in w}
    # cap at FAMILY_MAX and redistribute
    for _ in range(10):
        over = {f for f in sh if sh[f] > FAMILY_MAX}
        if not over:
            break
        rest = sum(sh[f] for f in sh if f not in over)
        extra = sum(sh[f] - FAMILY_MAX for f in over)
        for f in sh:
            sh[f] = FAMILY_MAX if f in over else sh[f] + extra * sh[f] / rest
    return {f: int(round(sh[f] * n)) for f in sh}, sh


def sample():
    rng = random.Random(SEED)
    with open(os.path.join(WORK, 'filter_counts.json')) as f:
        counts = json.load(f)
    # --- de-duplicate: exact V segments, keep the record with the highest redundancy as representative
    best = {}
    seen_rows = collections.Counter()
    seen_red = collections.Counter()
    studies_of = collections.defaultdict(set)
    n_in = 0
    with gzip.open(os.path.join(WORK, 'filtered_segments.tsv.gz'), 'rt') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            n_in += 1
            seg = p[0]
            seen_rows[seg] += 1
            red = int(p[3])
            seen_red[seg] += red
            studies_of[seg].add(p[4])
            if seg not in best or red > int(best[seg][3]):
                best[seg] = p
    n_unique = len(best)
    print('segments before dedup', n_in, 'unique', n_unique)
    # sequences identical between studies/donors are ambiguous for caps: keep, but record (n_studies column)
    recs = list(best.values())
    recs.sort(key=lambda p: p[0])  # deterministic order independent of file order
    rng.shuffle(recs)
    grp = study_groups()
    for p in recs:
        p.append(grp[p[4]])                 # p[14] = paper group (p[13] = FR1 length in nt)
        p.append(donor_id(p[4], p[5]))      # p[15] = donor key
    studies = sorted({p[14] for p in recs})
    donors = collections.Counter((p[14], p[15]) for p in recs)
    study_cap = max(STUDY_CAP, 1.5 / len(studies))
    study_cap = min(study_cap, 1.0)
    donor_cap = DONOR_CAP
    n_donors = len(donors)
    if donor_cap * n_donors < 1.3:
        donor_cap = 1.3 / n_donors
    smax, dmax = int(study_cap * N_SAMPLE), int(donor_cap * N_SAMPLE)
    print('studies', len(studies), 'donors', n_donors, 'study cap', smax, 'donor cap', dmax)
    fams = collections.Counter(family(p[1]) for p in recs)
    targets, shares = family_targets([f for f in fams if f in NATURAL], N_SAMPLE)
    chosen, cs, cd, cf = [], collections.Counter(), collections.Counter(), collections.Counter()
    by_fam = collections.defaultdict(list)
    for p in recs:
        by_fam[family(p[1])].append(p)

    chosen_set = set()
    def take(fam, quota, fam_max):
        got = 0
        for p in by_fam[fam]:
            if got >= quota or cf[fam] >= fam_max:
                break
            if id(p) in chosen_set:
                continue
            if cs[p[14]] >= smax or cd[(p[14], p[15])] >= dmax:
                continue
            chosen.append(p)
            chosen_set.add(id(p))
            cs[p[14]] += 1
            cd[(p[14], p[15])] += 1
            cf[fam] += 1
            got += 1
        return got
    # pass 1: family targets, in rounds so that no family exhausts the study/donor caps of the others
    fam_cap_abs = int(FAMILY_MAX * N_SAMPLE)
    for rnd in range(1, 11):
        for fam, t in sorted(targets.items(), key=lambda kv: kv[1]):
            take(fam, int(t * rnd / 10) - cf[fam], fam_cap_abs)
    shortfall = N_SAMPLE - len(chosen)
    # pass 2: fill the remainder from the families with the most material left, respecting the family maximum
    while shortfall > 0:
        progress = 0
        for fam in sorted(by_fam, key=lambda f: -len(by_fam[f])):
            if fam not in NATURAL:
                continue
            progress += take(fam, min(shortfall, 200), fam_cap_abs)
            shortfall = N_SAMPLE - len(chosen)
            if shortfall <= 0:
                break
        if progress == 0:
            break
    print('sampled', len(chosen), 'of', N_SAMPLE, 'requested')
    # deterministic output order: by study, subject, then shuffled order retained
    order = {id(p): i for i, p in enumerate(recs)}
    chosen.sort(key=lambda p: (p[14], p[15], order[id(p)]))
    # --- write
    fa = open(os.path.join(HERE, 'oas_human_ighv_v_segments.fasta'), 'w')
    md = open(os.path.join(HERE, 'oas_human_ighv_metadata.tsv'), 'w')
    md.write('\t'.join(['id', 'study', 'paper_group', 'subject', 'donor', 'run', 'file', 'isotype', 'disease', 'vaccine', 'b_source',
                        'b_cell_type', 'v_call', 'v_family', 'v_gene', 'v_identity_pct', 'fr1_length', 'n_seen_records',
                        'n_seen_redundancy', 'n_studies_with_segment', 'v_segment_length']) + '\n')
    cnt = collections.Counter()
    for p in chosen:
        seg, v, ident, red, study, subj, run, fname, iso, dis, vac, bsrc, btype = p[:13]
        fr1 = p[13]
        key = (p[14], p[15])
        cnt[key] += 1
        sid = 'OAS_%s_%s_%d' % (re.sub(r'[^A-Za-z0-9]+', '', p[14]), re.sub(r'[^A-Za-z0-9]+', '', p[15]), cnt[key])
        fa.write('>%s\n%s\n' % (sid, seg))
        md.write('\t'.join([sid, study, p[14], subj, p[15], run, fname, iso, dis, vac, bsrc, btype, v, family(v), gene(v),
                            ident, fr1, str(seen_rows[seg]), str(seen_red[seg]), str(len(studies_of[seg])),
                            str(len(seg))]) + '\n')
    fa.close()
    md.close()
    # --- summary json for the README
    summ = {'n_in_after_filters': n_in, 'n_unique_segments': n_unique, 'n_sampled': len(chosen),
            'study_cap': smax, 'donor_cap': dmax, 'n_studies': len(studies), 'n_donors': n_donors,
            'family_targets': targets, 'family_target_share': shares, 'family_pool': dict(fams),
            'family_sampled': dict(cf), 'study_sampled': dict(cs),
            'donor_sampled': {'%s|%s' % k: v for k, v in cd.items()},
            'isotype_sampled': dict(collections.Counter(p[8] for p in chosen)),
            'gene_sampled': dict(collections.Counter(gene(p[1]) for p in chosen))}
    with open(os.path.join(WORK, 'sample_summary.json'), 'w') as f:
        json.dump(summ, f, indent=1)


if __name__ == '__main__':
    stages = sys.argv[1:] or ['select', 'stream', 'sample']
    for s in stages:
        {'select': select, 'stream': stream, 'sample': sample}[s]()
