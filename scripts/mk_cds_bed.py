#!/usr/bin/env python3
import argparse
import gzip
import io
import sys
import re


def open_text_maybe_gz(path: str):
    if path.endswith('.gz'):
        return io.TextIOWrapper(gzip.open(path, 'rb'))
    return open(path, 'rt')


def main():
    ap = argparse.ArgumentParser(description='Extract CDS features from Ensembl GTF to BED (0-based, half-open), remapping contig names for mouse to desired style (ucsc: chr*, MT->chrM; ensembl: 1.., MT).')
    ap.add_argument('--gtf', required=True, help='Ensembl GTF (mouse)')
    ap.add_argument('--out-bed', required=True, help='Output BED path')
    ap.add_argument('--contigs', nargs='*', default=None, help='Restrict to these contigs (e.g., chr1 chr2 chrX). If omitted, include all.')
    ap.add_argument('--style', choices=['ucsc','ensembl'], default='ucsc', help='Chromosome naming style for output')
    args = ap.parse_args()

    def map_chrom(c):
        if args.style == 'ucsc':
            if c == 'M' or c == 'MT':
                return 'chrM'
            return f'chr{c}'
        else:
            # ensembl style (no chr), keep MT as MT
            return 'MT' if c in ('M', 'MT') else f'{c}'

    contig_set = set(args.contigs) if args.contigs else None

    n = 0
    out = open(args.out_bed, 'wt')
    with open_text_maybe_gz(args.gtf) as fh:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            parts = line.rstrip('\n\r').split('\t')
            if len(parts) < 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs = parts
            if feature != 'CDS':
                continue
            # gene_id
            m = re.search(r'gene_id "([^"]+)"', attrs)
            if not m:
                continue
            gene_id = m.group(1)
            # gene_name (optional)
            m = re.search(r'gene_name "([^"]+)"', attrs)
            gene_name = m.group(1) if m else gene_id
            out_chrom = map_chrom(chrom)
            if contig_set and out_chrom not in contig_set:
                continue
            try:
                s0 = int(start) - 1
                e0 = int(end)
            except ValueError:
                continue
            # BED: chrom, start, end, name
            out.write(f"{out_chrom}\t{s0}\t{e0}\t{gene_id}\t0\t{strand}\n")
            n += 1
    out.close()
    sys.stderr.write(f"Wrote {n} CDS records to {args.out_bed}\n")


if __name__ == '__main__':
    main()
