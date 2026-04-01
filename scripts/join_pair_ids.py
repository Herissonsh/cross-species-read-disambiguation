#!/usr/bin/env python3
import argparse


def load_ids(path: str) -> set:
    s = set()
    with open(path, 'rt') as f:
        for line in f:
            q = line.strip()
            if not q:
                continue
            core = q.split('/')[0]
            s.add(core)
    return s


def main():
    ap = argparse.ArgumentParser(description='Join accepted read IDs from mates and keep only pairs present in both')
    ap.add_argument('--ids-r1', required=True)
    ap.add_argument('--ids-r2', required=True)
    ap.add_argument('--out-ids', required=True)
    args = ap.parse_args()
    r1 = load_ids(args.ids_r1)
    r2 = load_ids(args.ids_r2)
    common = r1.intersection(r2)
    with open(args.out_ids, 'w') as f:
        for q in common:
            f.write(q + '\n')


if __name__ == '__main__':
    main()

