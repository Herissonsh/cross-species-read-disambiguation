#!/usr/bin/env python3
import sys
from pathlib import Path


def prefix_fasta(in_path: str, out_path: str, prefix: str) -> None:
    prefix = str(prefix)
    with (Path(in_path).open("rt") if not str(in_path).endswith(".gz") else __import__("gzip").open(in_path, "rt")) as inp, \
         Path(out_path).open("wt") as out:
        for line in inp:
            if line.startswith(">"):
                header = line[1:].rstrip("\n\r")
                if header:
                    # keep full header after first token
                    parts = header.split(None, 1)
                    name = parts[0]
                    rest = (" " + parts[1]) if len(parts) > 1 else ""
                    out.write(f">{prefix}{name}{rest}\n")
                else:
                    out.write(f">{prefix}\n")
            else:
                out.write(line)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.stderr.write("Usage: prefix_fasta.py <in.fa[.gz]> <out.fa> <prefix>\n")
        sys.exit(1)
    prefix_fasta(sys.argv[1], sys.argv[2], sys.argv[3])

