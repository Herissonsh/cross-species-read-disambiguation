#!/usr/bin/env python3
import argparse


def load_ids(path: str) -> set:
    s = set()
    with open(path, 'rt') as f:
        for line in f:
            s.add(line.strip())
    return s


def main():
    ap = argparse.ArgumentParser(description='Filter FASTQ by read IDs (exact match of header without @, up to first whitespace)')
    ap.add_argument('--fastq', required=True)
    ap.add_argument('--ids', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--stats', default=None, help='Optional TSV to write stats: total, kept, filtered')
    args = ap.parse_args()

    ids = load_ids(args.ids)
    out = open(args.out, 'w')
    total = 0
    kept = 0
    with open(args.fastq, 'r') as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline()
            p = f.readline()
            q = f.readline()
            hid = h.strip().split()[0]
            if hid.startswith('@'):
                hid = hid[1:]
            total += 1
            if hid in ids:
                out.write(h)
                out.write(s)
                out.write(p)
                out.write(q)
                kept += 1
    out.close()
    print(f'kept {kept} reads')
    if args.stats:
        with open(args.stats, 'w') as sf:
            sf.write('total_reads\tkept\tfiltered\tkept_pct\n')
            filt = total - kept
            pct = (kept / total * 100.0) if total else 0.0
            sf.write(f'{total}\t{kept}\t{filt}\t{pct:.2f}\n')


if __name__ == '__main__':
    main()
