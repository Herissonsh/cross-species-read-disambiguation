#!/usr/bin/env python3
import argparse


def load_ids(path: str) -> set:
    s = set()
    with open(path, 'rt') as f:
        for line in f:
            s.add(line.strip())
    return s


def main():
    ap = argparse.ArgumentParser(description='Filter PE FASTQ by core QNAMEs (no /1,/2); keep pair only if name present')
    ap.add_argument('--r1', required=True)
    ap.add_argument('--r2', required=True)
    ap.add_argument('--ids', required=True, help='File with core QNAMEs to keep')
    ap.add_argument('--out-r1', required=True)
    ap.add_argument('--out-r2', required=True)
    ap.add_argument('--stats', default=None)
    args = ap.parse_args()

    keep = load_ids(args.ids)
    total = 0
    kept = 0
    o1 = open(args.out_r1, 'w')
    o2 = open(args.out_r2, 'w')
    f1 = open(args.r1, 'r')
    f2 = open(args.r2, 'r')
    while True:
        h1 = f1.readline()
        h2 = f2.readline()
        if not h1 or not h2:
            break
        s1 = f1.readline(); p1 = f1.readline(); q1 = f1.readline()
        s2 = f2.readline(); p2 = f2.readline(); q2 = f2.readline()
        n1 = h1.strip().split()[0]
        n2 = h2.strip().split()[0]
        if n1.startswith('@'): n1=n1[1:]
        if n2.startswith('@'): n2=n2[1:]
        # core name without /1,/2
        core1 = n1.split('/')[0]
        core2 = n2.split('/')[0]
        total += 1
        if core1 == core2 and core1 in keep:
            o1.write('@'+n1+'\n'); o1.write(s1); o1.write(p1); o1.write(q1)
            o2.write('@'+n2+'\n'); o2.write(s2); o2.write(p2); o2.write(q2)
            kept += 1
    o1.close(); o2.close(); f1.close(); f2.close()
    if args.stats:
        with open(args.stats, 'w') as sf:
            sf.write('total_pairs\tkept\tfiltered\tkept_pct\n')
            filt = total - kept
            pct = (kept/total*100.0) if total else 0.0
            sf.write(f'{total}\t{kept}\t{filt}\t{pct:.2f}\n')
    print(f'kept {kept} pairs out of {total}')


if __name__ == '__main__':
    main()

