"""
Download a genome assembly from NCBI given an accession number.
Usage: python download_genomes.py --accession GCA_000000000.1 --outdir data/raw_genomes
"""

import argparse
import subprocess
import zipfile
import shutil
from pathlib import Path


def download(accession: str, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    zip_path = outdir / f"{accession}.zip"

    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "genome",
        "--filename", str(zip_path),
    ]
    subprocess.run(cmd, check=True)

    extract_dir = outdir / f"{accession}_extract"
    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(extract_dir)

    fasta_candidates = list(extract_dir.glob(f"ncbi_dataset/data/{accession}/*.fna"))
    if not fasta_candidates:
        raise FileNotFoundError(f"No FASTA found for {accession}")

    final_path = outdir / f"{accession}.fasta"
    shutil.copy(fasta_candidates[0], final_path)

    zip_path.unlink()
    shutil.rmtree(extract_dir)

    print(f"Saved {accession} -> {final_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--accession", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    download(args.accession, Path(args.outdir))