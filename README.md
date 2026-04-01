# Cross-species read disambiguation pipeline

Snakemake pipeline for species-specific read assignment in human-to-mouse xenograft scRNA-seq data using exact-match Bowtie alignment with BLAST validation.

**Publication:** Shubin A., Liu S., Church G., Hunter C. "Evidence for intercellular mRNA transfer in human-to-mouse xenograft models"

## Overview

The pipeline identifies mouse-specific sequencing reads in single-cell transcriptomes of human cells recovered from xenograft mouse hosts. It implements a two-stage strategy:

1. **Bowtie alignment** (zero mismatches) against human and mouse genomes for initial species assignment
2. **BLAST validation** (100% identity, full-length) against species-specific cDNA/ncRNA databases to eliminate ambiguous reads

```
Input FASTQs
    │
    ▼
Entropy filter (H ≥ 1.6 bits, N-fraction ≤ 0.2)
    │
    ▼
Bowtie → human genome (v=0)
    │
    ├── aligned → human reads
    └── unmapped ─┐
                  ▼
          Bowtie → mouse genome (v=0)
                  │
                  ▼
          Name-sort → BAM to FASTA
                  │
                  ▼
          BLAST vs mouse cDNA+ncRNA ──┐
          BLAST vs human cDNA+ncRNA ──┤
                                      ▼
                              Select unambiguous mouse reads
                              (bitscore ≥ 50, delta ≥ 20)
                                      │
                                      ▼
                              Filter BAM by accepted IDs
                                      │
                              ┌───────┴───────┐
                              ▼               ▼
                      HTSeq-count      IGV-ready BAMs
                      (mouse genes)    (chr remapping)
                              │
                              ▼
                      Count matrix     CDS coverage
                      (genes × cells)  analysis
```

## Requirements

- [Snakemake](https://snakemake.readthedocs.io/) ≥ 7.0
- [Conda](https://docs.conda.io/) or [Mamba](https://mamba.readthedocs.io/)

All software dependencies (Bowtie 1.3.1, samtools, BLAST+, HTSeq, Python packages) are managed automatically via conda environments defined in `envs/`.

## Quick start

### 1. Prepare sample sheet

Create `config/samples.tsv` with columns:

| sample_id | layout | fastq1 | fastq2 |
|-----------|--------|--------|--------|
| SRR3654816 | SE | data/SRR3654816.fastq.gz | |
| SRR5374373 | PE | data/SRR5374373_1.fastq.gz | data/SRR5374373_2.fastq.gz |

- `layout`: `SE` (single-end) or `PE` (paired-end)
- `fastq2`: leave empty for SE samples

### 2. Provide reference genomes

Either place files at the paths specified in `config/config.yaml`, or let the pipeline download them automatically from Ensembl (requires internet access).

**References used in the publication:**
- Human: GRCh38 primary assembly + GTF (Ensembl release 110)
- Mouse: GRCm39 primary assembly + GTF (Ensembl release 110)
- BLAST databases: Ensembl release 110 cDNA + ncRNA for both species

### 3. Run

```bash
snakemake --use-conda --cores 8
```

For cluster execution (e.g., SLURM):

```bash
snakemake --use-conda --profile slurm --jobs 50
```

## Output

| Path | Description |
|------|-------------|
| `results_bowtie/counts/matrices/mouse_counts.tsv` | Gene × cell count matrix (mouse-specific reads) |
| `results_bowtie/counts/matrices/mouse_counts__summary.tsv` | Per-sample summary statistics |
| `results_bowtie/igv/mouse/{sample}.bam` | IGV-ready BAMs with UCSC-style chromosome names |
| `results_bowtie/coverage/reports/mouse/coverage_matrix.tsv` | CDS coverage matrix (fraction of CDS covered per gene per cell) |
| `results_bowtie/blast/{sample}.blast_filter_stats.tsv` | Per-sample BLAST filtering statistics |

## Pipeline parameters

Key parameters are set in `config/config.yaml`:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `entropy.H_min` | 1.6 | Shannon entropy threshold (bits) for low-complexity filtering |
| `entropy.max_N_fraction` | 0.2 | Maximum fraction of ambiguous bases |
| `bowtie_exact.human_mismatch_max` | 0 | Bowtie mismatches for human alignment |
| `bowtie_exact.mouse_mismatch_max` | 0 | Bowtie mismatches for mouse alignment |
| `blast.min_bitscore` | 50 | Minimum BLAST bitscore for a valid hit |
| `blast.delta_bitscore` | 20 | Minimum bitscore advantage of mouse over human hit |
| `coverage.mouse.min_frac` | 0.8 | CDS coverage threshold for "intact" transcripts |

## Datasets analyzed in the publication

| Dataset | GEO Accession | Subgroups | Layout | Cells |
|---------|---------------|-----------|--------|-------|
| Barnyard control | GSE63473 | Barnyard | SE | 35 |
| Renal cell carcinoma PDX | GSE73122 | mRCC, pRCC | SE | 118 |
| Breast cancer / ALL PDX | GSE83142 | nonLRC, LRC, PDXnt, PDXt | SE | 172 |
| Mouse leukemia co-culture | GSE96981 | Day 3, Day 10, Day 15 | PE | 154 |
| Human-only control | GSE142648 | — | SE | 100 |

## File structure

```
├── Snakefile              # Pipeline (43 rules)
├── config/
│   └── config.yaml        # All parameters
├── scripts/               # 23 Python scripts + 1 AWK script
│   ├── run_bowtie_human.py
│   ├── run_bowtie_mouse.py
│   ├── entropy_filter.py
│   ├── blast_reads_topbits.py
│   ├── select_unambig_from_blast.py
│   ├── filter_bam_by_ids.py
│   ├── merge_counts.py
│   └── ...
├── envs/                  # Conda environment definitions
│   ├── bowtie.yaml
│   ├── blast.yaml
│   ├── htseq.yaml
│   ├── star.yaml          # samtools operations
│   ├── coverage.yaml
│   └── utils.yaml
├── LICENSE
└── README.md
```

## Citation

If you use this pipeline, please cite:

> Shubin A., Liu S., Church G., Hunter C. "Evidence for intercellular mRNA transfer in human-to-mouse xenograft models." *Nucleic Acids Research* (2026).

## License

MIT License. See [LICENSE](LICENSE).
