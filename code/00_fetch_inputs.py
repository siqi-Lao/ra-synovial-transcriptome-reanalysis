#!/usr/bin/env python3
"""Fetch missing GEO series matrices into a local inputs directory.
Public release does not distribute third-party matrices, mapping or Hallmark library.
Manually obtain remaining inputs from input_manifest.csv, then run verify_inputs.py
for exact SHA-256 comparison with the original analysis snapshots.
"""
import hashlib
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
INP = HERE.parent / "inputs"

SERIES = {
    "GSE198520_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198520/matrix/GSE198520_series_matrix.txt.gz",
    "GSE97165_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE971nnn/GSE97165/matrix/GSE97165_series_matrix.txt.gz",
    "GSE24742_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE24742/matrix/GSE24742_series_matrix.txt.gz",
    "GSE172188_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE172nnn/GSE172188/matrix/GSE172188_series_matrix.txt.gz",
    "GSE45867_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE458nnn/GSE45867/matrix/GSE45867_series_matrix.txt.gz",
}
MANUAL = {
    "GSE198520_counts.txt.gz": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198520 "
                               "(Supplementary file: gene-level featureCounts table)",
    "GSE97165_counts.txt.gz": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97165 "
                              "(Supplementary file: RSEM gene-level expected counts)",
    "GPL570_biomart.tsv": "Ensembl BioMart export, dataset hsapiens_gene_ensembl, "
                          "attributes affy_hg_u133_plus_2 + hgnc_symbol, no filter",
}
ADDITIONAL_REQUIRED = {
    "hallmark_enrichr.txt": "MSigDB Hallmark, Enrichr library MSigDB_Hallmark_2020",
    "inhouse_fibro_modules.json": "in-house fibroblast module definition (bundled)",
}


def check(path):
    if not path.exists():
        return None
    h = hashlib.sha256(path.read_bytes()).hexdigest()[:12]
    return f"{path.name}  {path.stat().st_size/1e6:.2f} MB  sha256:{h}…"


def main():
    if not INP.exists():
        INP.mkdir(parents=True)
    only_verify = "--verify" in sys.argv
    missing = []
    for name, url in SERIES.items():
        dst = INP / name
        if not dst.exists() and not only_verify:
            print("downloading", name)
            tmp = dst.with_suffix(dst.suffix + ".part")
            urllib.request.urlretrieve(url, tmp)
            tmp.rename(dst)
        s = check(dst)
        print(s if s else f"MISSING  {name}")
        if not s:
            missing.append((name, url))
    for name, where in {**MANUAL, **ADDITIONAL_REQUIRED}.items():
        s = check(INP / name)
        print(s if s else f"MISSING  {name}  -> {where}")
        if not s:
            missing.append((name, where))
    if missing:
        print("\nstill needed:")
        for n, w in missing:
            print(f"  {n}: {w}")
    else:
        print("\nall inputs present")


if __name__ == "__main__":
    main()
