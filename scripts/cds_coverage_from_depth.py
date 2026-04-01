#!/usr/bin/env python3
import argparse
import sys
import os
from collections import defaultdict
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read_bed_per_gene(bed_path):
    per_gene = defaultdict(lambda: defaultdict(list))  # gene -> chrom -> list of (start,end)
    with open(bed_path, 'rt') as fh:
        for line in fh:
            if not line.strip():
                continue
            chrom, s, e, gene_id, *rest = line.rstrip('\n\r').split('\t')
            s = int(s); e = int(e)
            per_gene[gene_id][chrom].append((s, e))
    # Merge per gene
    merged_by_gene = {}
    for gid, chrom_map in per_gene.items():
        merged_by_gene[gid] = []
        for chrom, ivals in chrom_map.items():
            ivals.sort()
            cs, ce = ivals[0]
            for s, e in ivals[1:]:
                if s <= ce:
                    ce = max(ce, e)
                else:
                    merged_by_gene[gid].append((chrom, cs, ce))
                    cs, ce = s, e
            merged_by_gene[gid].append((chrom, cs, ce))
    # Build per-contig index and gene lengths
    per_contig = defaultdict(list)
    gene_lengths = {}
    for gid, ivals in merged_by_gene.items():
        total = 0
        for chrom, s, e in ivals:
            per_contig[chrom].append((s, e, gid))
            total += (e - s)
        gene_lengths[gid] = total
    for chrom in per_contig:
        per_contig[chrom].sort(key=lambda x: (x[0], x[1]))
    return per_contig, gene_lengths, merged_by_gene


def load_gene_intervals_merged(bed_path):
    per_contig, gene_lengths, merged = read_bed_per_gene(bed_path)
    return merged


def compute_coverage_from_depth(depth_path, gene_intervals_by_contig):
    CoveredCounts = defaultdict(int)
    DepthSums = defaultdict(int)
    PositionsByGene = defaultdict(list)  # store sparse positions for later plotting
    current_contig = None
    intervals = []
    idx = 0

    def load_contig(chrom):
        nonlocal current_contig, intervals, idx
        current_contig = chrom
        intervals = gene_intervals_by_contig.get(chrom, [])
        idx = 0

    load_contig(None)

    with open(depth_path, 'rt') as fh:
        for line in fh:
            parts = line.rstrip('\n\r').split('\t')
            if len(parts) < 3:
                continue
            chrom, pos_s, depth_s = parts[0], parts[1], parts[2]
            pos = int(pos_s) - 1  # convert to 0-based
            depth = int(depth_s)
            if chrom != current_contig:
                load_contig(chrom)
            # advance idx to first interval that may contain pos
            while idx < len(intervals) and intervals[idx][1] <= pos:
                idx += 1
            if idx >= len(intervals):
                continue
            s, e, gene = intervals[idx]
            if s <= pos < e and depth > 0:
                CoveredCounts[gene] += 1
                DepthSums[gene] += depth
                PositionsByGene[gene].append((chrom, pos, depth))
            # else: pos before current interval end; depth not in any gene interval
    return CoveredCounts, DepthSums, PositionsByGene


def plot_gene(gene_id, merged_intervals, positions_list, out_png, title):
    # Build CDS-length vector with zeros, fill from positions_list
    # merged_intervals: list of (chrom,s,e) in order; positions_list: list of (chrom,pos,depth)
    spans = []
    total_len = 0
    for chrom, s, e in merged_intervals:
        spans.append((chrom, s, e, total_len))
        total_len += (e - s)
    vec = np.zeros(total_len, dtype=np.int32)
    # Fill
    # Build per contig sorted positions for faster lookups
    by_chrom = defaultdict(list)
    for chrom, pos, depth in positions_list:
        by_chrom[chrom].append((pos, depth))
    for chrom in by_chrom:
        by_chrom[chrom].sort()
    for chrom, s, e, offset in spans:
        arr = by_chrom.get(chrom, [])
        if not arr:
            continue
        j = 0
        for pos, depth in arr:
            if pos < s:
                continue
            if pos >= e:
                break
            vec[offset + (pos - s)] = depth
    # Plot
    x = np.arange(1, len(vec) + 1)
    plt.figure(figsize=(8, 2.2))
    plt.plot(x, vec, lw=1)
    plt.xlabel('CDS position (bp)')
    plt.ylabel('Depth')
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_png, dpi=160)
    plt.close()


def main():
    ap = argparse.ArgumentParser(description='Compute per-gene CDS covered fraction and plots using samtools depth and BED of gene CDS union.')
    ap.add_argument('--gene-bed', required=True, help='BED file with merged CDS per gene: chrom start end gene_id')
    ap.add_argument('--depth', required=True, help='samtools depth output file (without -aa) restricted to --gene-bed')
    ap.add_argument('--outdir', required=True, help='Output directory for per-sample coverage artifacts')
    ap.add_argument('--gene-names', default=None, help='Optional TSV mapping: gene_id\tgene_name')
    ap.add_argument('--min-frac', type=float, default=0.8, help='Min fraction covered for inclusion in the top-20 report')
    ap.add_argument('--top-tsv', default=None, help='Optional explicit output path for the top-20 table')
    ap.add_argument('--coverage-tsv', default=None, help='Optional explicit output path for the full per-gene coverage table')
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    intervals_by_contig, gene_lengths, merged_by_gene = read_bed_per_gene(args.gene_bed)
    CoveredCounts, DepthSums, PositionsByGene = compute_coverage_from_depth(args.depth, intervals_by_contig)

    names = {}
    if args.gene_names and os.path.exists(args.gene_names):
        with open(args.gene_names, 'rt') as fh:
            for line in fh:
                gid, gname = line.rstrip('\n\r').split('\t')
                names[gid] = gname

    # Compute metrics across all CDS genes
    rows_all = []
    rows_for_top = []
    for gid, glen in gene_lengths.items():
        if glen <= 0:
            continue
        covered = CoveredCounts.get(gid, 0)
        frac = covered / glen
        mean_cov = DepthSums.get(gid, 0) / glen
        rows_all.append((gid, glen, covered, frac, mean_cov))
        if frac >= args.min_frac:
            rows_for_top.append((gid, glen, covered, frac, mean_cov))

    rows_all.sort(key=lambda x: (x[0], x[1]))
    rows_for_top.sort(key=lambda x: (x[4], x[3], x[1]), reverse=True)
    top = rows_for_top[:20]

    # Write the per-gene coverage table (all CDS genes)
    all_out = args.coverage_tsv or os.path.join(args.outdir, 'coverage.tsv')
    os.makedirs(os.path.dirname(all_out) or '.', exist_ok=True)
    with open(all_out, 'wt') as f:
        f.write('gene_id\tgene_name\tcds_len\tcovered_bases\tfrac_covered\tmean_coverage\n')
        for gid, glen, covered, frac, mean_cov in rows_all:
            gname = names.get(gid, gid)
            f.write(f"{gid}\t{gname}\t{glen}\t{covered}\t{frac:.6f}\t{mean_cov:.6f}\n")

    # Write the top-20 summary table
    top_out = args.top_tsv or os.path.join(args.outdir, 'top20_genes.tsv')
    os.makedirs(os.path.dirname(top_out) or '.', exist_ok=True)
    with open(top_out, 'wt') as f:
        f.write('rank\tgene_id\tgene_name\tcds_len\tcovered_bases\tfrac_covered\tmean_coverage\n')
        for i, (gid, glen, covered, frac, mean_cov) in enumerate(top, 1):
            gname = names.get(gid, gid)
            f.write(f"{i}\t{gid}\t{gname}\t{glen}\t{covered}\t{frac:.4f}\t{mean_cov:.4f}\n")

    # Plots for top genes
    plots_dir = os.path.join(args.outdir, 'plots')
    os.makedirs(plots_dir, exist_ok=True)
    for i, (gid, glen, covered, frac, mean_cov) in enumerate(top, 1):
        gname = names.get(gid, gid)
        safe = re.sub(r'[^A-Za-z0-9._+-]+', '_', f"{gname}_{gid}")
        out_png = os.path.join(plots_dir, f"{i:02d}_{safe}.png")
        title = f"{i}. {gname} ({gid}) | L={glen} | covered={frac*100:.1f}% | mean={mean_cov:.2f}"
        plot_gene(gid, merged_by_gene.get(gid, []), PositionsByGene.get(gid, []), out_png, title)

    print(top_out)
    print(all_out)
    print(plots_dir)


if __name__ == '__main__':
    main()
