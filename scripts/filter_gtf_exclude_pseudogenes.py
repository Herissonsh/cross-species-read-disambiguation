#!/usr/bin/env python3
import sys
from typing import Dict, Set


def parse_attrs(s: str) -> Dict[str, str]:
    d: Dict[str, str] = {}
    for part in s.strip().split(';'):
        part = part.strip()
        if not part:
            continue
        if ' "' in part:
            k, v = part.split(' "', 1)
            d[k.strip()] = v.rstrip('"')
        elif ' ' in part:
            k, v = part.split(' ', 1)
            d[k.strip()] = v.strip().strip('"')
    return d


def main() -> int:
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: filter_gtf_exclude_pseudogenes.py <in.gtf> <out.gtf>\n")
        return 2
    in_path, out_path = sys.argv[1], sys.argv[2]

    # Pass 1: collect gene_ids marked as pseudogene
    pseudo_genes: Set[str] = set()
    with open(in_path, 'rt') as fh:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            cols = line.rstrip('\n\r').split('\t')
            if len(cols) < 9:
                continue
            if cols[2] != 'gene':
                continue
            attrs = parse_attrs(cols[8])
            gid = attrs.get('gene_id') or attrs.get('geneId')
            biotype = attrs.get('gene_biotype') or attrs.get('gene_type') or ''
            if gid and ('pseudogene' in biotype.lower()):
                pseudo_genes.add(gid)

    # Pass 2: write all records whose gene_id is not in pseudo set
    with open(in_path, 'rt') as fh, open(out_path, 'wt') as out:
        for line in fh:
            if line.startswith('#'):
                out.write(line)
                continue
            cols = line.rstrip('\n\r').split('\t')
            if len(cols) < 9:
                out.write(line)
                continue
            attrs = parse_attrs(cols[8])
            gid = attrs.get('gene_id') or attrs.get('geneId')
            if gid and gid in pseudo_genes:
                continue
            out.write(line)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

