#!/usr/bin/env python3
import sys
import csv
from pathlib import Path
from typing import List, Dict, Tuple


def read_htseq_counts(path: str) -> Tuple[Dict[str, int], Dict[str, int]]:
    expr: Dict[str, int] = {}
    summary: Dict[str, int] = {}
    with open(path, 'r') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) != 2:
                continue
            gene, val = parts[0], parts[1]
            try:
                count = int(float(val))
            except ValueError:
                continue
            if gene.startswith('__'):
                summary[gene] = count
            else:
                expr[gene] = count
    return expr, summary


def write_matrix(out_path: str, sample_order: List[str], sample_to_file: Dict[str, str]) -> Tuple[Dict[str, Dict[str, int]], List[str]]:
    # Load all counts
    all_genes = set()
    expr_by_sample: Dict[str, Dict[str, int]] = {}
    summary_by_sample: Dict[str, Dict[str, int]] = {}
    for s in sample_order:
        expr, summary = read_htseq_counts(sample_to_file[s])
        expr_by_sample[s] = expr
        summary_by_sample[s] = summary
        all_genes.update(expr.keys())

    genes_sorted = sorted(all_genes)
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, 'w', newline='') as out:
        w = csv.writer(out, delimiter='\t')
        w.writerow(['gene_id'] + sample_order)
        for g in genes_sorted:
            row = [g]
            for s in sample_order:
                row.append(expr_by_sample[s].get(g, 0))
            w.writerow(row)
    # Return summaries to write separately
    return summary_by_sample, sorted({k for d in summary_by_sample.values() for k in d.keys()})


def write_summary(out_path: str, sample_order: List[str], summaries: Dict[str, Dict[str, int]], summary_keys: List[str]) -> None:
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, 'w', newline='') as out:
        w = csv.writer(out, delimiter='\t')
        w.writerow(['summary'] + sample_order)
        for key in summary_keys:
            row = [key]
            for s in sample_order:
                row.append(summaries.get(s, {}).get(key, 0))
            w.writerow(row)


def main_snake(smk):
    species = smk.params['species']
    samples = smk.params['samples']
    files = smk.input
    sample_to_file = dict(zip(samples, files))
    matrix_path = smk.output.matrix
    summary_path = smk.output.summary
    summaries, summary_keys = write_matrix(matrix_path, samples, sample_to_file)
    write_summary(summary_path, samples, summaries, summary_keys)


if __name__ == '__main__':
    try:
        snakemake  # type: ignore
    except NameError:
        sys.stderr.write('This script is intended to be executed via Snakemake script directive')
        sys.exit(2)
    main_snake(snakemake)  # type: ignore

