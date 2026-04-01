#!/usr/bin/env python3
import sys
import json
import math
import gzip
from pathlib import Path
from typing import Tuple, Optional


def open_maybe_gz(path: str, mode: str):
    if path.endswith('.gz'):
        return gzip.open(path, mode)
    return open(path, mode)


def shannon_entropy(seq: str) -> float:
    # compute Shannon entropy in bits over A/C/G/T; ignore Ns in probability
    seq_u = seq.upper()
    counts = {b: 0 for b in 'ACGT'}
    valid = 0
    for c in seq_u:
        if c in counts:
            counts[c] += 1
            valid += 1
    if valid == 0:
        return 0.0
    ent = 0.0
    for b in 'ACGT':
        if counts[b] > 0:
            p = counts[b] / valid
            ent -= p * math.log2(p)
    return ent


def n_fraction(seq: str) -> float:
    if not seq:
        return 0.0
    return seq.upper().count('N') / len(seq)


def read_fastq_records(handle):
    while True:
        h = handle.readline()
        if not h:
            return
        s = handle.readline()
        p = handle.readline()
        q = handle.readline()
        if not q:
            return
        yield h.rstrip('\n'), s.rstrip('\n'), p.rstrip('\n'), q.rstrip('\n')


def filter_se(in1: str, out_pass: str, out_fail: str, qc_json: str, qc_tsv: str, H_min: float, max_N_fraction: float) -> None:
    total = kept = failed = 0
    with open_maybe_gz(in1, 'rt') as fin, gzip.open(out_pass, 'wt') as fpass, gzip.open(out_fail, 'wt') as ffail:
        for h, s, p, q in read_fastq_records(fin):
            total += 1
            ent = shannon_entropy(s)
            nfrac = n_fraction(s)
            ok = (ent >= H_min) and (nfrac <= max_N_fraction)
            out = fpass if ok else ffail
            if ok:
                kept += 1
            else:
                failed += 1
            out.write(f"{h}\n{s}\n{p}\n{q}\n")
    qc = {
        'layout': 'SE',
        'total_reads': total,
        'kept_reads': kept,
        'failed_reads': failed,
        'H_min': H_min,
        'max_N_fraction': max_N_fraction,
    }
    Path(qc_json).parent.mkdir(parents=True, exist_ok=True)
    with open(qc_json, 'w') as jh:
        json.dump(qc, jh, indent=2)
    with open(qc_tsv, 'w') as th:
        th.write('metric\tvalue\n')
        for k, v in qc.items():
            th.write(f"{k}\t{v}\n")


def filter_pe(in1: str, in2: str, out1_pass: str, out2_pass: str, out1_fail: str, out2_fail: str, qc_json: str, qc_tsv: str, H_min: float, max_N_fraction: float, keep_orphan: bool) -> None:
    total_pairs = kept_pairs = failed_pairs = orphan_reads = 0
    with open_maybe_gz(in1, 'rt') as f1, open_maybe_gz(in2, 'rt') as f2, \
         gzip.open(out1_pass, 'wt') as p1, gzip.open(out2_pass, 'wt') as p2, \
         gzip.open(out1_fail, 'wt') as u1, gzip.open(out2_fail, 'wt') as u2:
        while True:
            r1 = [f1.readline() for _ in range(4)]
            r2 = [f2.readline() for _ in range(4)]
            if not r1[0] or not r2[0]:
                break
            total_pairs += 1
            s1, s2 = r1[1].rstrip('\n'), r2[1].rstrip('\n')
            ok1 = (shannon_entropy(s1) >= H_min) and (n_fraction(s1) <= max_N_fraction)
            ok2 = (shannon_entropy(s2) >= H_min) and (n_fraction(s2) <= max_N_fraction)
            if ok1 and ok2:
                kept_pairs += 1
                p1.writelines(r1)
                p2.writelines(r2)
            else:
                failed_pairs += 1
                u1.writelines(r1)
                u2.writelines(r2)
                if keep_orphan:
                    if ok1 and not ok2:
                        orphan_reads += 1
                        p1.writelines(r1)
                    elif ok2 and not ok1:
                        orphan_reads += 1
                        p2.writelines(r2)
    qc = {
        'layout': 'PE',
        'total_pairs': total_pairs,
        'kept_pairs': kept_pairs,
        'failed_pairs': failed_pairs,
        'orphans_written': orphan_reads if keep_orphan else 0,
        'H_min': H_min,
        'max_N_fraction': max_N_fraction,
        'keep_orphan': keep_orphan,
    }
    Path(qc_json).parent.mkdir(parents=True, exist_ok=True)
    with open(qc_json, 'w') as jh:
        json.dump(qc, jh, indent=2)
    with open(qc_tsv, 'w') as th:
        th.write('metric\tvalue\n')
        for k, v in qc.items():
            th.write(f"{k}\t{v}\n")


def main_snake(smk):
    p = smk.params
    H_min = float(p.get('H_min', 1.6))
    max_N_fraction = float(p.get('max_N_fraction', 0.2))
    keep_orphan = bool(p.get('keep_orphan', False))
    layout = str(p.get('layout', 'SE')).upper()
    if layout == 'SE':
        filter_se(smk.input[0], smk.output.pass_r1, smk.output.low_r1, smk.output.qc_json, smk.output.qc_tsv, H_min, max_N_fraction)
        # create empty R2 outputs to satisfy output contracts
        if hasattr(smk.output, 'pass_r2') and smk.output.pass_r2:
            with gzip.open(smk.output.pass_r2, 'wt') as _o:
                pass
        if hasattr(smk.output, 'low_r2') and smk.output.low_r2:
            with gzip.open(smk.output.low_r2, 'wt') as _o:
                pass
    else:
        filter_pe(smk.input.r1, smk.input.r2, smk.output.pass_r1, smk.output.pass_r2, smk.output.low_r1, smk.output.low_r2, smk.output.qc_json, smk.output.qc_tsv, H_min, max_N_fraction, keep_orphan)


if __name__ == '__main__':
    try:
        snakemake  # type: ignore
    except NameError as e:  # pragma: no cover
        sys.stderr.write('This script is intended to be run via Snakemake script directive\n')
        sys.exit(2)
    main_snake(snakemake)  # type: ignore
