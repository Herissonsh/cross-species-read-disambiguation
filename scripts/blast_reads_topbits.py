#!/usr/bin/env python3
import argparse
import subprocess
import sys


def run_blast(query_fa: str, db: str, threads: int) -> dict:
    """Run BLAST and return dict qid -> best bitscore, enforcing full-length, zero-mismatch matches.

    We require:
    - 100% identity (pident == 100.0)
    - full query coverage in a single HSP (length == qlen; achieved via -qcov_hsp_perc 100 and -max_hsps 1)
    - ungapped alignment
    Matches not satisfying these constraints are ignored.
    """
    cmd = [
        'blastn',
        '-task', 'megablast',
        '-query', query_fa,
        '-db', db,
        # Enforce strict matching
        '-perc_identity', '100',
        '-qcov_hsp_perc', '100',
        '-max_hsps', '1',
        '-ungapped',
        '-dust', 'no',
        # Emit required fields for validation
        '-outfmt', '6 qseqid qlen length pident mismatch bitscore',
        '-max_target_seqs', '1',
        '-num_threads', str(threads)
    ]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    best = {}
    for line in p.stdout:
        parts = line.strip().split('\t')
        if len(parts) != 6:
            # skip malformed lines
            continue
        qid, qlen_s, length_s, pident_s, mismatch_s, bits_s = parts
        try:
            qlen = int(float(qlen_s))
            length = int(float(length_s))
            pident = float(pident_s)
            mism = int(float(mismatch_s))
            bits = float(bits_s)
        except ValueError:
            continue
        # Enforce full-length, zero-mismatch
        if length != qlen or pident < 100.0 or mism != 0:
            continue
        if qid not in best or bits > best[qid]:
            best[qid] = bits
    p.wait()
    if p.returncode != 0:
        sys.stderr.write('blastn failed\n')
        sys.exit(2)
    return best


def main():
    ap = argparse.ArgumentParser(description='Run blastn and emit top bitscore per query')
    ap.add_argument('--query', required=True)
    ap.add_argument('--db', required=True)
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()
    best = run_blast(args.query, args.db, args.threads)
    with open(args.out, 'w') as f:
        for k, v in best.items():
            f.write(f'{k}\t{v}\n')


if __name__ == '__main__':
    main()
