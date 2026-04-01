#!/usr/bin/env python3
import argparse


def main():
    ap = argparse.ArgumentParser(description='Convert FASTQ to FASTA (simple)')
    ap.add_argument('--fastq', required=True)
    ap.add_argument('--fasta', required=True)
    args = ap.parse_args()
    out = open(args.fasta, 'w')
    with open(args.fastq, 'r') as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline()
            f.readline()  # plus
            f.readline()  # qual
            hid = h.strip().split()[0]
            if hid.startswith('@'):
                hid = hid.replace('@', '>', 1)
            else:
                hid = '>' + hid
            out.write(hid + '\n')
            out.write(s)
    out.close()


if __name__ == '__main__':
    main()

