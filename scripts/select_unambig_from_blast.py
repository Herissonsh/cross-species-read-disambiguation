#!/usr/bin/env python3
import argparse


def load_bits(path: str) -> dict:
    d = {}
    with open(path, 'rt') as f:
        for line in f:
            q, b = line.rstrip('\n').split('\t')
            d[q] = float(b)
    return d


def main():
    ap = argparse.ArgumentParser(description='Select unambiguous mouse reads based on BLAST bitscores')
    ap.add_argument('--mouse-tsv', required=True)
    ap.add_argument('--human-tsv', required=True)
    ap.add_argument('--min-bitscore', type=float, default=50.0)
    ap.add_argument('--delta', type=float, default=20.0)
    ap.add_argument('--out-ids', required=True)
    args = ap.parse_args()

    bm = load_bits(args.mouse_tsv)
    bh = load_bits(args.human_tsv)
    keep = []
    for q, mbit in bm.items():
        if mbit < args.min_bitscore:
            continue
        hbit = bh.get(q, None)
        if hbit is None or (mbit - hbit) >= args.delta:
            keep.append(q)
    with open(args.out_ids, 'w') as f:
        for q in keep:
            f.write(q + '\n')


if __name__ == '__main__':
    main()

