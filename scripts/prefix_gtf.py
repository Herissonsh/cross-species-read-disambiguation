#!/usr/bin/env python3
import sys
from pathlib import Path


def prefix_gtf(in_path: str, out_path: str, prefix: str) -> None:
    with (Path(in_path).open("rt") if not str(in_path).endswith(".gz") else __import__("gzip").open(in_path, "rt")) as inp, \
         Path(out_path).open("wt") as out:
        for line in inp:
            if not line or line.startswith("#"):
                out.write(line)
                continue
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) < 9:
                out.write(line)
                continue
            parts[0] = f"{prefix}{parts[0]}"
            out.write("\t".join(parts) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.stderr.write("Usage: prefix_gtf.py <in.gtf[.gz]> <out.gtf> <prefix>\n")
        sys.exit(1)
    prefix_gtf(sys.argv[1], sys.argv[2], sys.argv[3])

