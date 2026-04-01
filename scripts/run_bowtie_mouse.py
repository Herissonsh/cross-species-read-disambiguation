#!/usr/bin/env python3
import argparse
import gzip
import os
import shutil
import subprocess
import tempfile
from pathlib import Path


def decompress_fastq(src: str, tmpdir: Path) -> Path:
    src_path = Path(src)
    tmp_path = tmpdir / (src_path.stem + ".fastq")
    if src_path.suffix == ".gz" or (len(src_path.suffixes) > 1 and src_path.suffixes[-1] == ".gz"):
        with gzip.open(src_path, "rb") as fin, open(tmp_path, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    else:
        shutil.copy(src_path, tmp_path)
    return tmp_path


def run_cmd(cmd, log_handle):
    proc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=log_handle)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}")


def ensure_empty_bam(bam_path: Path, bai_path: Path, ref_fasta: str, threads: int, log_handle):
    """Create an empty BAM (and BAI) when there are no reads to align."""
    if not ref_fasta:
        raise RuntimeError("Cannot create empty BAM without --ref-fasta when FASTQ has no reads")
    bam_path.parent.mkdir(parents=True, exist_ok=True)
    bai_path.parent.mkdir(parents=True, exist_ok=True)
    # Ensure FASTA index exists; suppress errors if already indexed
    subprocess.run(["samtools", "faidx", ref_fasta], stdout=subprocess.DEVNULL, stderr=log_handle)
    cmd = [
        "samtools",
        "view",
        "-b",
        "-T",
        ref_fasta,
        "/dev/null",
    ]
    with open(bam_path, "wb") as fh:
        proc = subprocess.run(cmd, stdout=fh, stderr=log_handle)
        if proc.returncode != 0:
            raise RuntimeError(f"Command failed: {' '.join(cmd)}")
    index_cmd = [
        "samtools",
        "index",
        "-@",
        str(threads),
        str(bam_path),
        str(bai_path),
    ]
    run_cmd(index_cmd, log_handle)


def main():
    ap = argparse.ArgumentParser(description="Run Bowtie (mouse) and produce BAM output.")
    ap.add_argument("--layout", choices=["SE", "PE"], required=True)
    ap.add_argument("--read1", required=True)
    ap.add_argument("--read2")
    ap.add_argument("--index", required=True)
    ap.add_argument("--mismatch", type=int, default=0)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--out-bam", required=True)
    ap.add_argument("--out-bai", required=True)
    ap.add_argument("--log", required=True)
    ap.add_argument("--ref-fasta")
    args = ap.parse_args()

    tmpdir = Path(tempfile.mkdtemp(prefix="bowtie_mouse_"))
    log_path = Path(args.log)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    bam_path = Path(args.out_bam)
    bam_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        tmp_r1 = decompress_fastq(args.read1, tmpdir)
        tmp_r2 = None
        if args.layout == "PE":
            if not args.read2:
                raise ValueError("PE layout but --read2 missing")
            tmp_r2 = decompress_fastq(args.read2, tmpdir)
        tmp_r1_empty = tmp_r1.stat().st_size == 0
        tmp_r2_empty = tmp_r2.stat().st_size == 0 if tmp_r2 else False

        sam_path = tmpdir / "out.sam"
        with log_path.open("w") as logfh:
            if args.layout == "SE":
                if tmp_r1_empty:
                    ensure_empty_bam(bam_path, Path(args.out_bai), args.ref_fasta, args.threads, logfh)
                    return
                cmd = [
                    "bowtie",
                    "-v",
                    str(args.mismatch),
                    "-p",
                    str(args.threads),
                    "--phred33-quals",
                    "-x",
                    args.index,
                    "-q",
                    str(tmp_r1),
                    "-S",
                    str(sam_path),
                ]
            else:
                if tmp_r1_empty and tmp_r2_empty:
                    ensure_empty_bam(bam_path, Path(args.out_bai), args.ref_fasta, args.threads, logfh)
                    return
                if tmp_r1_empty != tmp_r2_empty:
                    raise RuntimeError("Paired FASTQ inputs inconsistent (one empty, one non-empty)")
                cmd = [
                    "bowtie",
                    "-v",
                    str(args.mismatch),
                    "-p",
                    str(args.threads),
                    "--phred33-quals",
                    "-x",
                    args.index,
                    "-1",
                    str(tmp_r1),
                    "-2",
                    str(tmp_r2),
                    "-S",
                    str(sam_path),
                ]
            run_cmd(cmd, logfh)

            sort_cmd = [
                "samtools",
                "sort",
                "-@",
                str(args.threads),
                "-o",
                str(bam_path),
                str(sam_path),
            ]
            run_cmd(sort_cmd, logfh)

            index_cmd = [
                "samtools",
                "index",
                "-@",
                str(args.threads),
                str(bam_path),
                str(args.out_bai),
            ]
            run_cmd(index_cmd, logfh)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
        if os.path.exists(sam_path := tmpdir / "out.sam"):
            try:
                sam_path.unlink()
            except OSError:
                pass


if __name__ == "__main__":
    main()
