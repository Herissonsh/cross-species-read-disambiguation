#!/usr/bin/env python3
import sys


def is_pseudogene_header(h: str) -> bool:
    s = h.strip()
    low = s.lower()
    # Ensembl cDNA headers typically carry gene_biotype: and transcript_biotype:
    # Fallback to substring check for 'pseudogene'
    return ('gene_biotype:pseudogene' in low) or \
           ('transcript_biotype:pseudogene' in low) or \
           ('pseudogene' in low)


def stream_filter(in_fa: str, out_fa: str) -> int:
    kept = 0
    total = 0
    with open(in_fa, 'rt') as inp, open(out_fa, 'wt') as out:
        write = False
        header = ''
        for line in inp:
            if line.startswith('>'):
                total += 1
                header = line[1:].strip()
                write = not is_pseudogene_header(header)
                if write:
                    out.write(line)
                    kept += 1
            else:
                if write:
                    out.write(line)
    sys.stderr.write(f"Filtered cDNA: kept {kept} of {total} entries\n")
    return 0


def main() -> int:
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: filter_cdna_fasta_exclude_pseudogenes.py <in.fa> <out.fa>\n")
        return 2
    return stream_filter(sys.argv[1], sys.argv[2])


if __name__ == '__main__':
    raise SystemExit(main())

