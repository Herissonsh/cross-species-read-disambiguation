#!/usr/bin/env python3
import argparse
import sys
from collections import defaultdict


def parse_pseudogene_intervals(gtf_path: str):
    intervals = defaultdict(list)
    with open(gtf_path, 'rt') as fh:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9:
                continue
            chrom, _, feature, start_s, end_s, _, _, _, attrs = parts
            if feature != 'gene':
                continue
            attrs_lower = attrs.lower()
            if 'pseudogene' not in attrs_lower:
                continue
            try:
                start = int(start_s) - 1  # to 0-based
                end = int(end_s)
            except ValueError:
                continue
            intervals[chrom].append((start, end))
    merged = {}
    for chrom, spans in intervals.items():
        if not spans:
            continue
        spans.sort()
        merged_list = []
        cur_s, cur_e = spans[0]
        for s, e in spans[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                merged_list.append((cur_s, cur_e))
                cur_s, cur_e = s, e
        merged_list.append((cur_s, cur_e))
        merged[chrom] = merged_list
    return merged


def write_fasta(header: str, seq_bytes: bytearray, handle):
    handle.write(f"{header}\n")
    line = 60
    seq_str = seq_bytes.decode('ascii')
    for i in range(0, len(seq_str), line):
        handle.write(seq_str[i:i + line] + "\n")


def mask_fasta(fasta_path: str, gtf_path: str, out_path: str):
    intervals = parse_pseudogene_intervals(gtf_path)
    total_masked = 0
    with open(fasta_path, 'rt') as src, open(out_path, 'wt') as dst:
        header = None
        seq_lines = []
        for line in src:
            if line.startswith('>'):
                if header is not None:
                    chrom = header.split()[0][1:]
                    seq_bytes, masked_bases = mask_sequence(chrom, seq_lines, intervals)
                    total_masked += masked_bases
                    write_fasta(header.strip(), seq_bytes, dst)
                header = line.strip()
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        if header is not None:
            chrom = header.split()[0][1:]
            seq_bytes, masked_bases = mask_sequence(chrom, seq_lines, intervals)
            total_masked += masked_bases
            write_fasta(header.strip(), seq_bytes, dst)
    sys.stderr.write(f"Masked {total_masked} bases across {len(intervals)} contigs\n")


def mask_sequence(chrom: str, seq_lines, intervals):
    if not seq_lines:
        return bytearray(), 0
    seq_bytes = bytearray(''.join(seq_lines).upper(), 'ascii')
    masked = 0
    spans = intervals.get(chrom, [])
    for start, end in spans:
        if start >= len(seq_bytes):
            continue
        e = min(end, len(seq_bytes))
        span_len = max(0, e - start)
        if span_len <= 0:
            continue
        seq_bytes[start:e] = b'N' * span_len
        masked += span_len
    return seq_bytes, masked


def main():
    ap = argparse.ArgumentParser(description="Mask pseudogene intervals in FASTA by replacing bases with 'N'.")
    ap.add_argument('--fasta', required=True, help='Input FASTA (unmasked).')
    ap.add_argument('--gtf', required=True, help='GTF with pseudogene annotations.')
    ap.add_argument('--out', required=True, help='Output FASTA with masked pseudogenes.')
    args = ap.parse_args()
    mask_fasta(args.fasta, args.gtf, args.out)


if __name__ == '__main__':
    main()
