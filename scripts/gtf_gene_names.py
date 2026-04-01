#!/usr/bin/env python3
import argparse
import gzip
import io
import re


def open_text_maybe_gz(path: str):
    if path.endswith('.gz'):
        return io.TextIOWrapper(gzip.open(path, 'rb'))
    return open(path, 'rt')


def main():
    ap = argparse.ArgumentParser(description='Extract mapping gene_id -> gene_name from GTF')
    ap.add_argument('--gtf', required=True)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    seen = set()
    with open_text_maybe_gz(args.gtf) as fh, open(args.out, 'wt') as out:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            parts = line.rstrip('\n\r').split('\t')
            if len(parts) < 9:
                continue
            if parts[2] != 'gene':
                continue
            attrs = parts[8]
            m1 = re.search(r'gene_id "([^"]+)"', attrs)
            if not m1:
                continue
            gid = m1.group(1)
            if gid in seen:
                continue
            m2 = re.search(r'gene_name "([^"]+)"', attrs)
            gname = m2.group(1) if m2 else gid
            out.write(f"{gid}\t{gname}\n")
            seen.add(gid)


if __name__ == '__main__':
    main()

