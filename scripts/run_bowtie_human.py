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


def gzip_file(src: Path, dst: Path):
    dst.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(dst, "wb") as fout, open(src, "rb") as fin:
        shutil.copyfileobj(fin, fout)


def write_empty_fastq(dst: Path):
    dst.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(dst, "wb"):
        pass


def run_cmd(cmd, log_handle):
    proc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=log_handle)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}")


def samtools_fastq_unmapped(bam: Path, layout: str, out_r1: Path, out_r2: Path, tmpdir: Path, log_handle):
    """Extract unmapped reads from BAM via samtools fastq and gzip outputs."""
    if layout == "SE":
        tmp_r1 = tmpdir / "unmapped_R1.fastq"
        with open(tmp_r1, "wb") as fh:
            cmd = [
                "samtools",
                "fastq",
                "-f",
                "4",
                str(bam),
            ]
            proc = subprocess.run(cmd, stdout=fh, stderr=log_handle)
            if proc.returncode != 0:
                raise RuntimeError(f"Command failed: {' '.join(cmd)}")
        if tmp_r1.exists() and tmp_r1.stat().st_size > 0:
            gzip_file(tmp_r1, out_r1)
        else:
            write_empty_fastq(out_r1)
        write_empty_fastq(out_r2)
    else:
        tmp_r1 = tmpdir / "unmapped_R1.fastq"
        tmp_r2 = tmpdir / "unmapped_R2.fastq"
        cmd = [
            "samtools",
            "fastq",
            "-@",
            "1",
            "-f",
            "12",
            "-1",
            str(tmp_r1),
            "-2",
            str(tmp_r2),
            "-0",
            os.devnull,
            "-s",
            os.devnull,
            str(bam),
        ]
        run_cmd(cmd, log_handle)
        if tmp_r1.exists() and tmp_r1.stat().st_size > 0:
            gzip_file(tmp_r1, out_r1)
        else:
            write_empty_fastq(out_r1)
        if tmp_r2.exists() and tmp_r2.stat().st_size > 0:
            gzip_file(tmp_r2, out_r2)
        else:
            write_empty_fastq(out_r2)


def main():
    ap = argparse.ArgumentParser(description="Run Bowtie (human) and capture unmapped reads.")
    ap.add_argument("--layout", choices=["SE", "PE"], required=True)
    ap.add_argument("--read1", required=True)
    ap.add_argument("--read2")
    ap.add_argument("--index", required=True)
    ap.add_argument("--mismatch", type=int, default=0)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--out-unmapped-r1", required=True)
    ap.add_argument("--out-unmapped-r2", required=True)
    ap.add_argument("--log", required=True)
    args = ap.parse_args()

    tmpdir = Path(tempfile.mkdtemp(prefix="bowtie_human_"))
    log_path = Path(args.log)
    log_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        tmp_r1 = decompress_fastq(args.read1, tmpdir)
        tmp_r2 = None
        if args.layout == "PE":
            if not args.read2:
                raise ValueError("PE layout but --read2 missing")
            tmp_r2 = decompress_fastq(args.read2, tmpdir)

        sam_path = tmpdir / "out.sam"
        bam_path = tmpdir / "out.bam"
        with log_path.open("w") as logfh:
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
            ]
            if args.layout == "SE":
                cmd += [str(tmp_r1), "-S", str(sam_path)]
            else:
                cmd += ["-1", str(tmp_r1), "-2", str(tmp_r2), "-S", str(sam_path)]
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

            samtools_fastq_unmapped(
                bam_path,
                args.layout,
                Path(args.out_unmapped_r1),
                Path(args.out_unmapped_r2),
                tmpdir,
                logfh,
            )
            bam_path.unlink(missing_ok=True)
            sam_path.unlink(missing_ok=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


if __name__ == "__main__":
    main()
