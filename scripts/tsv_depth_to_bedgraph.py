#!/usr/bin/env python3
import argparse
import os
from typing import Optional


def write_bedgraph(in_path: str, out_path: str, sample_name: Optional[str] = None, skip_zero: bool = True) -> None:
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(in_path, 'rt') as inp, open(out_path, 'wt') as out:
        name = sample_name or os.path.basename(in_path).split('.')[0]
        out.write(f'track type=bedGraph name="{name}_depth" description="depth to bedGraph" visibility=full\n')
        cur_chr = None
        cur_start0 = None
        cur_end = None
        cur_val = None
        for line in inp:
            parts = line.rstrip('\n\r').split('\t')
            if len(parts) < 3:
                continue
            chrom = parts[0]
            try:
                pos1 = int(parts[1])
                val = float(parts[2])
            except ValueError:
                continue
            if skip_zero and val <= 0:
                # flush previous run if switching away
                if cur_chr is not None and cur_start0 is not None:
                    out.write(f'{cur_chr}\t{cur_start0}\t{cur_end}\t{cur_val}\n')
                    cur_chr = None
                    cur_start0 = None
                    cur_end = None
                    cur_val = None
                continue
            start0 = pos1 - 1
            end = pos1
            if (chrom == cur_chr) and (cur_val == val) and (start0 == cur_end):
                # extend run
                cur_end = end
            else:
                # flush previous
                if cur_chr is not None:
                    out.write(f'{cur_chr}\t{cur_start0}\t{cur_end}\t{cur_val}\n')
                # start new run
                cur_chr = chrom
                cur_start0 = start0
                cur_end = end
                cur_val = val
        # flush last
        if cur_chr is not None:
            out.write(f'{cur_chr}\t{cur_start0}\t{cur_end}\t{cur_val}\n')


def main():
    ap = argparse.ArgumentParser(description='Convert samtools depth TSV to bedGraph for IGV (run-length encoded).')
    ap.add_argument('--input', required=True, help='depth TSV file (chrom pos depth)')
    ap.add_argument('--output', required=True, help='output bedGraph path')
    ap.add_argument('--name', default=None, help='track/sample name (optional)')
    ap.add_argument('--keep-zero', action='store_true', help='keep zero-coverage positions (default: drop zeros)')
    args = ap.parse_args()
    write_bedgraph(args.input, args.output, args.name, skip_zero=not args.keep_zero)


if __name__ == '__main__':
    main()

