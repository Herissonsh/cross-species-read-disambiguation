#!/usr/bin/env python3
import argparse
from typing import Set

import pysam


def load_ids(path: str) -> Set[str]:
    keep: Set[str] = set()
    with open(path, 'r') as fh:
        for line in fh:
            core = line.strip()
            if not core:
                continue
            core = core.split('/')[0]
            keep.add(core)
    return keep


def main() -> int:
    ap = argparse.ArgumentParser(description="Filter BAM to keep only read IDs from a list")
    ap.add_argument('--bam', required=True, help='Input BAM (sorted)')
    ap.add_argument('--ids', required=True, help='File with read IDs (one per line, core name)')
    ap.add_argument('--out', required=True, help='Filtered BAM output path')
    args = ap.parse_args()

    keep = load_ids(args.ids)
    if not keep:
        # still create empty BAM with header
        keep = set()

    with pysam.AlignmentFile(args.bam, 'rb') as inp, pysam.AlignmentFile(args.out, 'wb', template=inp) as out:
        for rec in inp:
            core = rec.query_name.split('/')[0]
            if core in keep:
                out.write(rec)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

