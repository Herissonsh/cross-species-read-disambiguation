"""
Cross-species read disambiguation pipeline (Bowtie + BLAST)

Publication: "Evidence for in vivo mRNA Transport Between Mammalian Cells"
Shubin A., Liu S., Church G., Hunter C.

This Snakefile contains only the pipeline branch used for the publication:
  FASTQ → entropy filter → Bowtie human (v=0) → unmapped → Bowtie mouse (v=0)
  → BLAST validation (100% identity) → select unambiguous mouse reads
  → HTSeq-count → count matrix → CDS coverage analysis → IGV BAMs

Usage:
  snakemake --use-conda --cores <N> -s Snakefile
"""

import csv
import os
from pathlib import Path

configfile: "config/config.yaml"
shell.executable("/bin/bash")

# ── Sample metadata ──

def read_samples(path):
    samples = []
    with open(path) as fh:
        dr = csv.DictReader(fh, delimiter='\t')
        for row in dr:
            sid = row.get('sample_id', '').strip()
            layout = row.get('layout', 'SE').strip().upper()
            fq1 = row.get('fastq1', '').strip()
            fq2 = row.get('fastq2', '').strip()
            if not sid or not fq1:
                continue
            samples.append({
                'sample_id': sid,
                'layout': layout,
                'fastq1': fq1,
                'fastq2': fq2,
            })
    assert samples, "No valid samples in samples.tsv"
    return samples

SAMPLES_TSV = config.get('samples_tsv', 'config/samples.tsv')
SAMPLES = read_samples(SAMPLES_TSV)
SAMPLE_IDS = [s['sample_id'] for s in SAMPLES]
SAMPLE_BY_ID = {s['sample_id']: s for s in SAMPLES}

SCRIPTS_DIR = Path(workflow.basedir) / "scripts"

# ── Output directory ──
OUTDIR = config.get('outdir', 'results')

# ── Reference paths ──
HUMAN_FA = config['human_fasta']
HUMAN_GTF = config['human_gtf']
MOUSE_FA_SOURCE = config.get('mouse_fasta_source', config['mouse_fasta'])
MOUSE_MASK_PSEUDOGENES = bool(config.get('mouse_mask_pseudogenes', False))
MOUSE_FA = config['mouse_fasta'] if MOUSE_MASK_PSEUDOGENES else MOUSE_FA_SOURCE
MOUSE_GTF = config['mouse_gtf']

# ── Combined reference (prefixed chromosomes) ──
REFDIR = f"{OUTDIR}/ref/combined"
HS_PREF_FASTA = f"{REFDIR}/hs.genome.fa"
MM_PREF_FASTA = f"{REFDIR}/mm.genome.fa"
MM_PREF_GTF = f"{REFDIR}/mm.gtf"

# ── IGV / Coverage ──
IGV_STYLE = config.get('igv', {}).get('chrom_style', 'ucsc')
COV_DIR = f"{OUTDIR}/coverage"
MOUSE_CDS_BED = f"{COV_DIR}/mouse_cds_{IGV_STYLE}.bed"
MOUSE_GENE_NAMES = f"{COV_DIR}/mouse_gene_names.tsv"
MOUSE_GTF_FILTERED = f"{OUTDIR}/ref/mouse_no_pseudogenes.gtf"
COV_ENABLE = bool(config.get('coverage', {}).get('mouse', {}).get('enable', False))

# ── BLAST settings ──
BLAST_CFG = config.get('blast', {})
MOUSE_CDNA_URL = BLAST_CFG.get('mouse_cdna_url') or \
    'https://ftp.ensembl.org/pub/release-110/fasta/mus_musculus/cdna/Mus_musculus.GRCm39.cdna.all.fa.gz'
HUMAN_CDNA_URL = BLAST_CFG.get('human_cdna_url') or \
    'https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz'
MOUSE_LNCRNA_URL = BLAST_CFG.get('mouse_lncrna_url') or \
    'https://ftp.ensembl.org/pub/release-110/fasta/mus_musculus/lncRNA/Mus_musculus.GRCm39.lncRNA.fa.gz'
HUMAN_LNCRNA_URL = BLAST_CFG.get('human_lncrna_url') or \
    'https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/lncRNA/Homo_sapiens.GRCh38.lncRNA.fa.gz'
BLAST_THREADS = int(BLAST_CFG.get('threads', 2))
BLAST_MINBITS = float(BLAST_CFG.get('min_bitscore', 50))
BLAST_DELTA = float(BLAST_CFG.get('delta_bitscore', 20))

BLAST_DIR = f"{OUTDIR}/blast_db"
MOUSE_CDNA_FA = f"{BLAST_DIR}/mouse.cdna.fa"
HUMAN_CDNA_FA = f"{BLAST_DIR}/human.cdna.fa"
MOUSE_LNCRNA_FA = f"{BLAST_DIR}/mouse.lncrna.fa"
HUMAN_LNCRNA_FA = f"{BLAST_DIR}/human.lncrna.fa"
MOUSE_BLAST_DB = f"{BLAST_DIR}/mouse_cdna"
HUMAN_BLAST_DB = f"{BLAST_DIR}/human_cdna"
MOUSE_CDNA_FA_FILTERED = f"{BLAST_DIR}/mouse.cdna.nopseudo.fa"
HUMAN_CDNA_FA_FILTERED = f"{BLAST_DIR}/human.cdna.nopseudo.fa"
MOUSE_LNCRNA_FA_FILTERED = f"{BLAST_DIR}/mouse.lncrna.nopseudo.fa"
HUMAN_LNCRNA_FA_FILTERED = f"{BLAST_DIR}/human.lncrna.nopseudo.fa"
MOUSE_BLAST_INPUT_FA = f"{BLAST_DIR}/mouse.cdna_lnc.fa"
HUMAN_BLAST_INPUT_FA = f"{BLAST_DIR}/human.cdna_lnc.fa"

# ── Bowtie settings ──
BOWTIE_CFG = config.get('bowtie_exact', {})
BOWTIE_OUTDIR = BOWTIE_CFG.get('outdir', 'results_bowtie')
BOWTIE_HUMAN_MISMATCH_MAX = int(BOWTIE_CFG.get('human_mismatch_max', 0))
BOWTIE_MOUSE_MISMATCH_MAX = int(BOWTIE_CFG.get('mouse_mismatch_max', 0))
BOWTIE_COV_DIR = f"{BOWTIE_OUTDIR}/coverage"

BOWTIE_REF_DIR = f"{BOWTIE_OUTDIR}/ref"
BOWTIE_HUMAN_INDEX_PREFIX = f"{BOWTIE_REF_DIR}/bowtie_human/index"
BOWTIE_MOUSE_INDEX_PREFIX = f"{BOWTIE_REF_DIR}/bowtie_mouse/index"
BOWTIE_HUMAN_INDEX_FILES = [
    f"{BOWTIE_HUMAN_INDEX_PREFIX}.{s}"
    for s in ["1.ebwt", "2.ebwt", "3.ebwt", "4.ebwt", "rev.1.ebwt", "rev.2.ebwt"]
]
BOWTIE_MOUSE_INDEX_FILES = [
    f"{BOWTIE_MOUSE_INDEX_PREFIX}.{s}"
    for s in ["1.ebwt", "2.ebwt", "3.ebwt", "4.ebwt", "rev.1.ebwt", "rev.2.ebwt"]
]

BOWTIE_HUMAN_DIR = f"{BOWTIE_OUTDIR}/human_bowtie"
BOWTIE_MOUSE_COORD_DIR = f"{BOWTIE_OUTDIR}/mouse_bowtie/coord"
BOWTIE_MOUSE_NAME_DIR = f"{BOWTIE_OUTDIR}/mouse_bowtie/name"
BOWTIE_MOUSE_COORD_FILTERED_DIR = f"{BOWTIE_OUTDIR}/mouse_bowtie/coord_filtered"
BOWTIE_MOUSE_NAME_FILTERED_DIR = f"{BOWTIE_OUTDIR}/mouse_bowtie/name_filtered"
BOWTIE_BLAST_DIR = f"{BOWTIE_OUTDIR}/blast"
BOWTIE_BLAST_SE_DIR = f"{BOWTIE_BLAST_DIR}/se"
BOWTIE_BLAST_PE_DIR = f"{BOWTIE_BLAST_DIR}/pe"
BOWTIE_COUNTS_DIR = f"{BOWTIE_OUTDIR}/counts"
BOWTIE_MATRIX_DIR = f"{BOWTIE_COUNTS_DIR}/matrices"
BOWTIE_MOUSE_COUNTS_DIR = f"{BOWTIE_COUNTS_DIR}/mouse"

# ── HTSeq settings ──
def htseq_stranded_value():
    v = config.get('htseq', {}).get('stranded', 'no')
    if isinstance(v, bool):
        return 'yes' if v else 'no'
    s = str(v).strip().lower()
    if s in {'true', 't', '1'}:
        return 'yes'
    if s in {'false', 'f', '0'}:
        return 'no'
    return s

# ── Helper functions ──

def filtered_fastqs(sample):
    s = SAMPLE_BY_ID[sample]
    base = f"{OUTDIR}/entropy/{sample}"
    if s['layout'] == 'SE':
        return [f"{base}.filtered_R1.fastq.gz"]
    else:
        return [f"{base}.filtered_R1.fastq.gz", f"{base}.filtered_R2.fastq.gz"]

def bowtie_mouse_unmapped_inputs(sample):
    files = [f"{BOWTIE_HUMAN_DIR}/{sample}.unmapped_R1.fastq.gz"]
    if SAMPLE_BY_ID[sample]['layout'] == 'PE':
        files.append(f"{BOWTIE_HUMAN_DIR}/{sample}.unmapped_R2.fastq.gz")
    return files

def blast_id_path(sample):
    if SAMPLE_BY_ID[sample]['layout'] == 'PE':
        return f"{BOWTIE_BLAST_PE_DIR}/{sample}.accepted_pairs.txt"
    return f"{BOWTIE_BLAST_SE_DIR}/{sample}.accepted_ids.txt"


# ══════════════════════════════════════════════════════════════
# rule all — default target
# ══════════════════════════════════════════════════════════════

rule all:
    input:
        f"{BOWTIE_MATRIX_DIR}/mouse_counts.tsv",
        f"{BOWTIE_MATRIX_DIR}/mouse_counts__summary.tsv",
        expand(f"{BOWTIE_OUTDIR}/igv/mouse/{{sample}}.bam", sample=SAMPLE_IDS),
        expand(f"{BOWTIE_OUTDIR}/igv/mouse/{{sample}}.bam.bai", sample=SAMPLE_IDS),
        (expand(f"{BOWTIE_COV_DIR}/reports/mouse/{{sample}}/coverage.tsv", sample=SAMPLE_IDS) +
         [f"{BOWTIE_COV_DIR}/reports/mouse/coverage_matrix.tsv"])
            if COV_ENABLE else [],


# ══════════════════════════════════════════════════════════════
# Reference preparation
# ══════════════════════════════════════════════════════════════

if MOUSE_MASK_PSEUDOGENES:
    rule mask_mouse_pseudogenes_fasta:
        input: fa=MOUSE_FA_SOURCE, gtf=MOUSE_GTF
        output: MOUSE_FA
        conda: "envs/utils.yaml"
        log: f"{OUTDIR}/logs/ref/mask_mouse_fasta.log"
        shell:
            r"""
            mkdir -p $(dirname {output}) $(dirname {log})
            python scripts/mask_pseudogenes_in_fasta.py --fasta {input.fa} --gtf {input.gtf} --out {output} &> {log}
            """

rule prefix_human_fasta:
    input: HUMAN_FA
    output: HS_PREF_FASTA
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/ref/prefix_human_fasta.log"
    shell:
        r"""
        mkdir -p $(dirname {output}) $(dirname {log})
        python scripts/prefix_fasta.py {input} {output} hs_
        """

rule prefix_mouse_fasta:
    input: MOUSE_FA
    output: MM_PREF_FASTA
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/ref/prefix_mouse_fasta.log"
    shell:
        r"""
        mkdir -p $(dirname {output}) $(dirname {log})
        python scripts/prefix_fasta.py {input} {output} mm_
        """

rule prefix_mouse_gtf:
    input: MOUSE_GTF_FILTERED
    output: MM_PREF_GTF
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/ref/prefix_mouse_gtf.log"
    shell:
        r"""
        mkdir -p $(dirname {output}) $(dirname {log})
        python scripts/prefix_gtf.py {input} {output} mm_
        """

rule filter_mouse_gtf_pseudogenes:
    input: MOUSE_GTF
    output: MOUSE_GTF_FILTERED
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/ref/filter_mouse_gtf_pseudogenes.log"
    shell:
        r"""
        mkdir -p $(dirname {output}) $(dirname {log})
        python scripts/filter_gtf_exclude_pseudogenes.py {input} {output} &> {log}
        """


# ══════════════════════════════════════════════════════════════
# BLAST database preparation
# ══════════════════════════════════════════════════════════════

rule download_mouse_cdna:
    output: MOUSE_CDNA_FA
    params: url=MOUSE_CDNA_URL
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/downloads/mouse_cdna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/download_file.py {params.url} {output} True &> {log}"

rule filter_mouse_cdna:
    input: MOUSE_CDNA_FA
    output: MOUSE_CDNA_FA_FILTERED
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/blastdb/mouse_filter_cdna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/filter_cdna_fasta_exclude_pseudogenes.py {input} {output} &> {log}"

rule download_mouse_lncrna:
    output: MOUSE_LNCRNA_FA
    params: url=MOUSE_LNCRNA_URL
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/downloads/mouse_lncrna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/download_file.py {params.url} {output} True &> {log}"

rule filter_mouse_lncrna:
    input: MOUSE_LNCRNA_FA
    output: MOUSE_LNCRNA_FA_FILTERED
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/blastdb/mouse_filter_lncrna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/filter_cdna_fasta_exclude_pseudogenes.py {input} {output} &> {log}"

rule merge_mouse_blast_transcripts:
    input: cdna=MOUSE_CDNA_FA_FILTERED, lnc=MOUSE_LNCRNA_FA_FILTERED
    output: MOUSE_BLAST_INPUT_FA
    shell: "mkdir -p $(dirname {output}) && cat {input.cdna} {input.lnc} > {output}"

rule download_human_cdna:
    output: HUMAN_CDNA_FA
    params: url=HUMAN_CDNA_URL
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/downloads/human_cdna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/download_file.py {params.url} {output} True &> {log}"

rule filter_human_cdna:
    input: HUMAN_CDNA_FA
    output: HUMAN_CDNA_FA_FILTERED
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/blastdb/human_filter_cdna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/filter_cdna_fasta_exclude_pseudogenes.py {input} {output} &> {log}"

rule download_human_lncrna:
    output: HUMAN_LNCRNA_FA
    params: url=HUMAN_LNCRNA_URL
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/downloads/human_lncrna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/download_file.py {params.url} {output} True &> {log}"

rule filter_human_lncrna:
    input: HUMAN_LNCRNA_FA
    output: HUMAN_LNCRNA_FA_FILTERED
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/blastdb/human_filter_lncrna.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/filter_cdna_fasta_exclude_pseudogenes.py {input} {output} &> {log}"

rule merge_human_blast_transcripts:
    input: cdna=HUMAN_CDNA_FA_FILTERED, lnc=HUMAN_LNCRNA_FA_FILTERED
    output: HUMAN_BLAST_INPUT_FA
    shell: "mkdir -p $(dirname {output}) && cat {input.cdna} {input.lnc} > {output}"

rule make_blast_db_mouse:
    input: MOUSE_BLAST_INPUT_FA
    output: f"{MOUSE_BLAST_DB}.nhr"
    conda: "envs/blast.yaml"
    log: f"{OUTDIR}/logs/blastdb/mouse.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && makeblastdb -in {input} -dbtype nucl -out {MOUSE_BLAST_DB} &> {log}"

rule make_blast_db_human:
    input: HUMAN_BLAST_INPUT_FA
    output: f"{HUMAN_BLAST_DB}.nhr"
    conda: "envs/blast.yaml"
    log: f"{OUTDIR}/logs/blastdb/human.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && makeblastdb -in {input} -dbtype nucl -out {HUMAN_BLAST_DB} &> {log}"


# ══════════════════════════════════════════════════════════════
# Pre-alignment entropy filtering
# ══════════════════════════════════════════════════════════════

rule entropy_filter:
    input:
        r1=lambda wc: SAMPLE_BY_ID[wc.sample]['fastq1'],
        r2=lambda wc: SAMPLE_BY_ID[wc.sample]['fastq2'] if SAMPLE_BY_ID[wc.sample]['layout'] == 'PE' and SAMPLE_BY_ID[wc.sample]['fastq2'] else []
    output:
        pass_r1=f"{OUTDIR}/entropy/{{sample}}.filtered_R1.fastq.gz",
        pass_r2=f"{OUTDIR}/entropy/{{sample}}.filtered_R2.fastq.gz",
        low_r1=f"{OUTDIR}/entropy/{{sample}}.lowcomplex_R1.fastq.gz",
        low_r2=f"{OUTDIR}/entropy/{{sample}}.lowcomplex_R2.fastq.gz",
        qc_json=f"{OUTDIR}/entropy/{{sample}}.qc.json",
        qc_tsv=f"{OUTDIR}/entropy/{{sample}}.qc.tsv"
    params:
        H_min=config.get('entropy', {}).get('H_min', 1.6),
        max_N_fraction=config.get('entropy', {}).get('max_N_fraction', 0.2),
        keep_orphan=config.get('entropy', {}).get('keep_orphan', False),
        layout=lambda wc: SAMPLE_BY_ID[wc.sample]['layout']
    threads: config['threads'].get('entropy', 4)
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/entropy/{{sample}}.log"
    script: "scripts/entropy_filter.py"


# ══════════════════════════════════════════════════════════════
# Bowtie index construction
# ══════════════════════════════════════════════════════════════

rule bowtie_index_human:
    input: HS_PREF_FASTA
    output: BOWTIE_HUMAN_INDEX_FILES
    conda: "envs/bowtie.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/bowtie_index/human.log"
    threads: 2
    shell: "mkdir -p $(dirname {BOWTIE_HUMAN_INDEX_PREFIX}) $(dirname {log}) && bowtie-build {input} {BOWTIE_HUMAN_INDEX_PREFIX} &> {log}"

rule bowtie_index_mouse:
    input: MM_PREF_FASTA
    output: BOWTIE_MOUSE_INDEX_FILES
    conda: "envs/bowtie.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/bowtie_index/mouse.log"
    threads: 2
    shell: "mkdir -p $(dirname {BOWTIE_MOUSE_INDEX_PREFIX}) $(dirname {log}) && bowtie-build {input} {BOWTIE_MOUSE_INDEX_PREFIX} &> {log}"


# ══════════════════════════════════════════════════════════════
# Step 1: Bowtie alignment to human genome (v=0)
# ══════════════════════════════════════════════════════════════

rule bowtie_align_human:
    input:
        idx=BOWTIE_HUMAN_INDEX_FILES,
        fq=lambda wc: filtered_fastqs(wc.sample)
    output:
        unmapped_r1=f"{BOWTIE_HUMAN_DIR}/{{sample}}.unmapped_R1.fastq.gz",
        unmapped_r2=f"{BOWTIE_HUMAN_DIR}/{{sample}}.unmapped_R2.fastq.gz"
    log: logfile=f"{BOWTIE_HUMAN_DIR}/logs/{{sample}}.log"
    params:
        layout=lambda wc: SAMPLE_BY_ID[wc.sample]['layout'],
        mismatch=BOWTIE_HUMAN_MISMATCH_MAX,
        index=BOWTIE_HUMAN_INDEX_PREFIX,
        read1=lambda wc, input: input.fq[0],
        read2_arg=lambda wc, input: f"--read2 {input.fq[1]}" if len(input.fq) > 1 else ""
    threads: config['threads'].get('star_align', 8)
    conda: "envs/bowtie.yaml"
    shell:
        r"""
        python scripts/run_bowtie_human.py \
          --layout {params.layout} --read1 {params.read1} {params.read2_arg} \
          --index {params.index} --mismatch {params.mismatch} --threads {threads} \
          --out-unmapped-r1 {output.unmapped_r1} --out-unmapped-r2 {output.unmapped_r2} \
          --log {log.logfile}
        """


# ══════════════════════════════════════════════════════════════
# Step 2: Bowtie alignment to mouse genome (v=0)
# ══════════════════════════════════════════════════════════════

rule bowtie_align_mouse:
    input:
        idx=BOWTIE_MOUSE_INDEX_FILES,
        fq=lambda wc: bowtie_mouse_unmapped_inputs(wc.sample)
    output:
        bam=f"{BOWTIE_MOUSE_COORD_DIR}/{{sample}}.bam",
        bai=f"{BOWTIE_MOUSE_COORD_DIR}/{{sample}}.bam.bai"
    log: logfile=f"{BOWTIE_MOUSE_COORD_DIR}/{{sample}}.log"
    params:
        layout=lambda wc: SAMPLE_BY_ID[wc.sample]['layout'],
        mismatch=BOWTIE_MOUSE_MISMATCH_MAX,
        index=BOWTIE_MOUSE_INDEX_PREFIX,
        read1=lambda wc, input: input.fq[0],
        read2_arg=lambda wc, input: f"--read2 {input.fq[1]}" if len(input.fq) > 1 else ""
    threads: config['threads'].get('star_align', 8)
    conda: "envs/bowtie.yaml"
    shell:
        r"""
        python scripts/run_bowtie_mouse.py \
          --layout {params.layout} --read1 {params.read1} {params.read2_arg} \
          --index {params.index} --mismatch {params.mismatch} --threads {threads} \
          --out-bam {output.bam} --out-bai {output.bai} \
          --ref-fasta {MM_PREF_FASTA} --log {log.logfile}
        """

rule namesort_mouse:
    input: f"{BOWTIE_MOUSE_COORD_DIR}/{{sample}}.bam"
    output: f"{BOWTIE_MOUSE_NAME_DIR}/{{sample}}.bam"
    threads: config['threads'].get('samtools', 4)
    conda: "envs/star.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/namesort/{{sample}}.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && samtools sort -n -@ {threads} -o {output} {input} &> {log}"


# ══════════════════════════════════════════════════════════════
# Step 3: BAM → FASTA for BLAST input
# ══════════════════════════════════════════════════════════════

rule bam_to_fasta_se:
    input: bam=f"{BOWTIE_MOUSE_NAME_DIR}/{{sample}}.bam"
    output:
        fq=f"{BOWTIE_BLAST_DIR}/{{sample}}.all.fastq",
        fa=f"{BOWTIE_BLAST_DIR}/{{sample}}.all.fasta"
    conda: "envs/star.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/blast/{{sample}}_bam2fq.log"
    run:
        if SAMPLE_BY_ID[wildcards.sample]['layout'] != 'SE':
            raise ValueError("SE rule used for PE sample")
        shell(f"""
            mkdir -p $(dirname {output.fq}) $(dirname {log})
            samtools fastq -n {input.bam} > {output.fq} 2> {log}
            samtools fasta -n {input.bam} > {output.fa} 2>> {log}
        """)

rule bam_to_fasta_pe:
    input: bam=f"{BOWTIE_MOUSE_NAME_DIR}/{{sample}}.bam"
    output:
        r1=f"{BOWTIE_BLAST_DIR}/{{sample}}.R1.fastq",
        r2=f"{BOWTIE_BLAST_DIR}/{{sample}}.R2.fastq",
        fa1=f"{BOWTIE_BLAST_DIR}/{{sample}}.R1.fasta",
        fa2=f"{BOWTIE_BLAST_DIR}/{{sample}}.R2.fasta"
    conda: "envs/star.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/blast/{{sample}}_bam2fq_pe.log"
    run:
        if SAMPLE_BY_ID[wildcards.sample]['layout'] != 'PE':
            raise ValueError("PE rule used for SE sample")
        shell(f"""
            mkdir -p $(dirname {output.r1}) $(dirname {log})
            samtools fastq -n -1 {output.r1} -2 {output.r2} {input.bam} 2> {log}
            python scripts/fastq_to_fasta.py --fastq {output.r1} --fasta {output.fa1}
            python scripts/fastq_to_fasta.py --fastq {output.r2} --fasta {output.fa2}
        """)


# ══════════════════════════════════════════════════════════════
# Step 4: BLAST validation (SE)
# ══════════════════════════════════════════════════════════════

rule blast_mouse_se:
    input: fa=f"{BOWTIE_BLAST_DIR}/{{sample}}.all.fasta", db=f"{MOUSE_BLAST_DB}.nhr"
    output: f"{BOWTIE_BLAST_SE_DIR}/{{sample}}.mouse.tsv"
    conda: "envs/blast.yaml"
    params: dbbase=MOUSE_BLAST_DB, threads=BLAST_THREADS
    shell: "mkdir -p $(dirname {output}) && python scripts/blast_reads_topbits.py --query {input.fa} --db {params.dbbase} --threads {params.threads} --out {output}"

rule blast_human_se:
    input: fa=f"{BOWTIE_BLAST_DIR}/{{sample}}.all.fasta", db=f"{HUMAN_BLAST_DB}.nhr"
    output: f"{BOWTIE_BLAST_SE_DIR}/{{sample}}.human.tsv"
    conda: "envs/blast.yaml"
    params: dbbase=HUMAN_BLAST_DB, threads=BLAST_THREADS
    shell: "mkdir -p $(dirname {output}) && python scripts/blast_reads_topbits.py --query {input.fa} --db {params.dbbase} --threads {params.threads} --out {output}"

rule select_unambig_se:
    input: m=f"{BOWTIE_BLAST_SE_DIR}/{{sample}}.mouse.tsv", h=f"{BOWTIE_BLAST_SE_DIR}/{{sample}}.human.tsv"
    output: f"{BOWTIE_BLAST_SE_DIR}/{{sample}}.accepted_ids.txt"
    conda: "envs/utils.yaml"
    params: minbits=BLAST_MINBITS, delta=BLAST_DELTA
    shell: "mkdir -p $(dirname {output}) && python scripts/select_unambig_from_blast.py --mouse-tsv {input.m} --human-tsv {input.h} --min-bitscore {params.minbits} --delta {params.delta} --out-ids {output}"


# ══════════════════════════════════════════════════════════════
# Step 4: BLAST validation (PE)
# ══════════════════════════════════════════════════════════════

rule blast_mouse_pe:
    input: fa1=f"{BOWTIE_BLAST_DIR}/{{sample}}.R1.fasta", fa2=f"{BOWTIE_BLAST_DIR}/{{sample}}.R2.fasta", db=f"{MOUSE_BLAST_DB}.nhr"
    output: t1=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R1.mouse.tsv", t2=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R2.mouse.tsv"
    conda: "envs/blast.yaml"
    params: dbbase=MOUSE_BLAST_DB, threads=BLAST_THREADS
    shell:
        r"""
        mkdir -p $(dirname {output.t1})
        python scripts/blast_reads_topbits.py --query {input.fa1} --db {params.dbbase} --threads {params.threads} --out {output.t1}
        python scripts/blast_reads_topbits.py --query {input.fa2} --db {params.dbbase} --threads {params.threads} --out {output.t2}
        """

rule blast_human_pe:
    input: fa1=f"{BOWTIE_BLAST_DIR}/{{sample}}.R1.fasta", fa2=f"{BOWTIE_BLAST_DIR}/{{sample}}.R2.fasta", db=f"{HUMAN_BLAST_DB}.nhr"
    output: t1=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R1.human.tsv", t2=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R2.human.tsv"
    conda: "envs/blast.yaml"
    params: dbbase=HUMAN_BLAST_DB, threads=BLAST_THREADS
    shell:
        r"""
        mkdir -p $(dirname {output.t1})
        python scripts/blast_reads_topbits.py --query {input.fa1} --db {params.dbbase} --threads {params.threads} --out {output.t1}
        python scripts/blast_reads_topbits.py --query {input.fa2} --db {params.dbbase} --threads {params.threads} --out {output.t2}
        """

rule select_unambig_pe:
    input:
        m1=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R1.mouse.tsv", m2=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R2.mouse.tsv",
        h1=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R1.human.tsv", h2=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R2.human.tsv"
    output:
        r1=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R1.accepted.txt",
        r2=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.R2.accepted.txt",
        pair=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.accepted_pairs.txt"
    conda: "envs/utils.yaml"
    params: minbits=BLAST_MINBITS, delta=BLAST_DELTA
    shell:
        r"""
        python scripts/select_unambig_from_blast.py --mouse-tsv {input.m1} --human-tsv {input.h1} --min-bitscore {params.minbits} --delta {params.delta} --out-ids {output.r1}
        python scripts/select_unambig_from_blast.py --mouse-tsv {input.m2} --human-tsv {input.h2} --min-bitscore {params.minbits} --delta {params.delta} --out-ids {output.r2}
        python scripts/join_pair_ids.py --ids-r1 {output.r1} --ids-r2 {output.r2} --out-ids {output.pair}
        """


# ══════════════════════════════════════════════════════════════
# Step 5: Filter reads by accepted BLAST IDs
# ══════════════════════════════════════════════════════════════

rule filter_fastq_se:
    input: fq=f"{BOWTIE_BLAST_DIR}/{{sample}}.all.fastq", ids=f"{BOWTIE_BLAST_SE_DIR}/{{sample}}.accepted_ids.txt"
    output: fqout=f"{BOWTIE_BLAST_DIR}/{{sample}}.mm_unambig.fastq", stats=f"{BOWTIE_BLAST_DIR}/{{sample}}.blast_filter_stats.tsv"
    conda: "envs/utils.yaml"
    shell: "python scripts/filter_fastq_by_ids.py --fastq {input.fq} --ids {input.ids} --out {output.fqout} --stats {output.stats}"

rule filter_fastq_pe:
    input: r1=f"{BOWTIE_BLAST_DIR}/{{sample}}.R1.fastq", r2=f"{BOWTIE_BLAST_DIR}/{{sample}}.R2.fastq", ids=f"{BOWTIE_BLAST_PE_DIR}/{{sample}}.accepted_pairs.txt"
    output: r1o=f"{BOWTIE_BLAST_DIR}/{{sample}}.mm_unambig.R1.fastq", r2o=f"{BOWTIE_BLAST_DIR}/{{sample}}.mm_unambig.R2.fastq", stats=f"{BOWTIE_BLAST_DIR}/{{sample}}.blast_filter_stats.tsv"
    conda: "envs/utils.yaml"
    shell: "python scripts/filter_fastq_by_ids_pe.py --r1 {input.r1} --r2 {input.r2} --ids {input.ids} --out-r1 {output.r1o} --out-r2 {output.r2o} --stats {output.stats}"

rule filter_mouse_bam:
    input:
        bam=f"{BOWTIE_MOUSE_COORD_DIR}/{{sample}}.bam",
        ids=lambda wc: blast_id_path(wc.sample)
    output:
        bam=f"{BOWTIE_MOUSE_COORD_FILTERED_DIR}/{{sample}}.bam",
        bai=f"{BOWTIE_MOUSE_COORD_FILTERED_DIR}/{{sample}}.bam.bai"
    conda: "envs/utils.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/filter_bam/{{sample}}.log"
    shell:
        r"""
        mkdir -p $(dirname {output.bam}) $(dirname {log})
        python scripts/filter_bam_by_ids.py --bam {input.bam} --ids {input.ids} --out {output.bam} &> {log}
        samtools index {output.bam} {output.bai}
        """

rule namesort_filtered_bam:
    input: f"{BOWTIE_MOUSE_COORD_FILTERED_DIR}/{{sample}}.bam"
    output: f"{BOWTIE_MOUSE_NAME_FILTERED_DIR}/{{sample}}.bam"
    threads: config['threads'].get('samtools', 4)
    conda: "envs/star.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/namesort_filtered/{{sample}}.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && samtools sort -n -@ {threads} -o {output} {input} &> {log}"


# ══════════════════════════════════════════════════════════════
# Step 6: HTSeq counting and matrix generation
# ══════════════════════════════════════════════════════════════

rule htseq_count_mouse:
    input: bam=f"{BOWTIE_MOUSE_NAME_FILTERED_DIR}/{{sample}}.bam", gtf=MM_PREF_GTF
    output: f"{BOWTIE_MOUSE_COUNTS_DIR}/{{sample}}.htseq.tsv"
    conda: "envs/htseq.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/htseq/mouse_{{sample}}.log"
    params:
        stranded=lambda wc: htseq_stranded_value(),
        mode=config.get('htseq', {}).get('mode', 'union'),
        etype=config.get('htseq', {}).get('type', 'exon'),
        idattr=config.get('htseq', {}).get('idattr', 'gene_id')
    shell:
        r"""
        mkdir -p $(dirname {output}) $(dirname {log})
        htseq-count -f bam -r name -s {params.stranded} -t {params.etype} -i {params.idattr} -m {params.mode} \
          {input.bam} {input.gtf} 2> {log} | sed 's/\r$//' > {output}
        """

rule merge_mouse_counts:
    input: expand(f"{BOWTIE_MOUSE_COUNTS_DIR}/{{sample}}.htseq.tsv", sample=SAMPLE_IDS)
    output:
        matrix=f"{BOWTIE_MATRIX_DIR}/mouse_counts.tsv",
        summary=f"{BOWTIE_MATRIX_DIR}/mouse_counts__summary.tsv"
    params: species='mouse', samples=SAMPLE_IDS
    conda: "envs/utils.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/matrix/mouse.log"
    script: "scripts/merge_counts.py"


# ══════════════════════════════════════════════════════════════
# Step 7: IGV-ready BAMs
# ══════════════════════════════════════════════════════════════

rule igv_bam_mouse:
    input: f"{BOWTIE_MOUSE_COORD_FILTERED_DIR}/{{sample}}.bam"
    output:
        bam=f"{BOWTIE_OUTDIR}/igv/mouse/{{sample}}.bam",
        bai=f"{BOWTIE_OUTDIR}/igv/mouse/{{sample}}.bam.bai"
    threads: config['threads'].get('samtools', 4)
    conda: "envs/star.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/igv/mouse_{{sample}}.log"
    params: chrom_style=config.get('igv', {}).get('chrom_style', 'ensembl')
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.bam}) $(dirname {log})
        tmp=$(mktemp)
        samtools view -@ {threads} -h {input} \
          | awk -v prefix="mm_" -v style="{params.chrom_style}" -f scripts/remap_bam_igv.awk \
          | samtools view -@ {threads} -b -o "$tmp" -
        samtools sort -@ {threads} -o {output.bam} "$tmp"
        rm -f "$tmp"
        samtools index {output.bam} {output.bai}
        """


# ══════════════════════════════════════════════════════════════
# Step 8: CDS coverage analysis (optional)
# ══════════════════════════════════════════════════════════════

rule mouse_cds_bed:
    input: MOUSE_GTF_FILTERED
    output: MOUSE_CDS_BED
    params: style=IGV_STYLE
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/coverage/mouse_bed.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/mk_cds_bed.py --gtf {input} --out-bed {output} --style {params.style} &> {log}"

rule mouse_gene_names:
    input: MOUSE_GTF_FILTERED
    output: MOUSE_GENE_NAMES
    conda: "envs/utils.yaml"
    log: f"{OUTDIR}/logs/coverage/mouse_gene_names.log"
    shell: "mkdir -p $(dirname {output}) $(dirname {log}) && python scripts/gtf_gene_names.py --gtf {input} --out {output} &> {log}"

rule mouse_depth:
    input:
        bed=MOUSE_CDS_BED,
        bam=lambda wc: f"{BOWTIE_OUTDIR}/igv/mouse/{wc.sample}.bam"
    output:
        depth=f"{BOWTIE_COV_DIR}/depth/mouse/{{sample}}.depth.tsv",
        bedgraph=f"{BOWTIE_COV_DIR}/depth/mouse/{{sample}}.bedgraph"
    conda: "envs/coverage.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/coverage/depth_mouse/{{sample}}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.depth}) $(dirname {output.bedgraph}) $(dirname {log})
        samtools depth -b {input.bed} {input.bam} > {output.depth} 2>> {log}
        python scripts/tsv_depth_to_bedgraph.py --input {output.depth} --output {output.bedgraph} >> {log} 2>&1
        """

rule mouse_cds_coverage:
    input:
        bed=MOUSE_CDS_BED,
        depth=f"{BOWTIE_COV_DIR}/depth/mouse/{{sample}}.depth.tsv",
        names=MOUSE_GENE_NAMES
    output:
        tsv=f"{BOWTIE_COV_DIR}/reports/mouse/{{sample}}/top20_genes.tsv",
        coverage=f"{BOWTIE_COV_DIR}/reports/mouse/{{sample}}/coverage.tsv"
    params: min_frac=float(config.get('coverage', {}).get('mouse', {}).get('min_frac', 0.8))
    conda: "envs/coverage.yaml"
    log: f"{BOWTIE_OUTDIR}/logs/coverage/report_mouse_{{sample}}.log"
    shell:
        r"""
        outdir=$(dirname {output.tsv})
        mkdir -p "$outdir" $(dirname {log})
        python scripts/cds_coverage_from_depth.py --gene-bed {input.bed} --depth {input.depth} --outdir "$outdir" \
          --gene-names {input.names} --min-frac {params.min_frac} --top-tsv {output.tsv} --coverage-tsv {output.coverage} &> {log}
        """

rule mouse_cds_coverage_matrix:
    input: expand(f"{BOWTIE_COV_DIR}/reports/mouse/{{sample}}/coverage.tsv", sample=SAMPLE_IDS)
    output: matrix=f"{BOWTIE_COV_DIR}/reports/mouse/coverage_matrix.tsv"
    params: sample_ids=SAMPLE_IDS
    conda: "envs/coverage.yaml"
    script: "scripts/build_coverage_matrix.py"
