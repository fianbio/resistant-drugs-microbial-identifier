

"""
Parse AMRFinderPlus, ResFinder, and RGI outputs for all samples,
harmonize gene names, and build a presence/absence matrix.

RGI note: only "Perfect" and "Strict" cut-off hits are counted
(excludes "Loose" hits, which are low-confidence). We also exclude
known intrinsic RND/MFS efflux pump genes that are near-universal
in E. coli chromosomes (not useful signal for acquired-resistance
comparison across isolates).
"""

import sys
import pandas as pd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from harmonize_gene_names import harmonize

# Intrinsic chromosomal systems to exclude from RGI hits — these are
# near-universal in E. coli/Salmonella genomes (efflux pumps, global
# regulators, chromosomal beta-lactamases) and are not useful markers
# of acquired resistance for presence/absence comparison across
# isolates. Checked as substrings against the ORIGINAL (un-stripped,
# lowercased) gene name, since harmonize() removes whitespace and
# would otherwise break prefix matching on multi-word names like
# "Escherichia coli acrA".
RGI_INTRINSIC_EXCLUDE_KEYWORDS = (
    "acra", "acrb", "acrd", "acre", "acrf", "acrs",
    "emra", "emrb", "emrk", "emrr", "emry", "emre",   # <- "emre" diperbaiki (sebelumnya "emrm")
    "mdta", "mdtb", "mdtc", "mdte", "mdtf", "mdtg", "mdth",
    "mdtm", "mdtn", "mdto", "mdtp", "mdfa",            # <- "mdfa" ditambahkan
    "tolc", "baer", "crp", "evga", "evgs", "gadw", "gadx",
    "mara", "soxs", "soxr", "rsma", "h-ns", "kdpe", "leuo",
    "ugd", "arnt", "baca", "epta", "pmrf", "msba", "yoji", "cpxa",
    "ec-", "kpne", "kpnf",
)

MIN_IDENTITY_PCT = 80  # exclude low-confidence distant homolog hits


def parse_amrfinderplus(path: str) -> set:
    df = pd.read_csv(path, sep="\t")
    if "Gene symbol" not in df.columns or df.empty:
        return set()
    return {harmonize(g) for g in df["Gene symbol"].dropna()}


def parse_resfinder(path: str) -> set:
    try:
        df = pd.read_csv(path, sep="\t")
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return set()
    gene_col = next((c for c in df.columns if "resistance gene" in c.lower()), None)
    if gene_col is None or df.empty:
        return set()
    return {harmonize(g) for g in df[gene_col].dropna()}


def parse_rgi(path: str) -> set:
    try:
        df = pd.read_csv(path, sep="\t")
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return set()
    if "Best_Hit_ARO" not in df.columns or df.empty:
        return set()

    if "Cut_Off" in df.columns:
        df = df[df["Cut_Off"].isin(["Perfect", "Strict"])]

    if "Model_type" in df.columns:
        df = df[df["Model_type"] == "protein homolog model"]

    # NEW: filter out low-identity hits (likely distant/spurious homologs)
    if "Best_Identities" in df.columns:
        df = df[df["Best_Identities"] >= MIN_IDENTITY_PCT]

    genes = set()
    for raw_name in df["Best_Hit_ARO"].dropna():
        name_lower = raw_name.lower()
        if any(keyword in name_lower for keyword in RGI_INTRINSIC_EXCLUDE_KEYWORDS):
            continue
        genes.add(harmonize(raw_name))
    return genes


def sample_id_from_path(path: str) -> str:
    p = Path(path)
    stem = p.stem
    if stem.lower().startswith("resfinder_results"):
        return p.parent.name
    return stem


def main():
    amrfinder_paths = snakemake.input.amrfinder
    resfinder_paths = snakemake.input.resfinder
    rgi_paths = snakemake.input.rgi

    samples = sorted({sample_id_from_path(p) for p in amrfinder_paths})

    per_sample_genes = {}
    concordance_rows = []

    amrfinder_by_sample = {sample_id_from_path(p): p for p in amrfinder_paths}
    resfinder_by_sample = {sample_id_from_path(p): p for p in resfinder_paths}
    rgi_by_sample = {sample_id_from_path(p): p for p in rgi_paths}

    for sample in samples:
        af_genes = parse_amrfinderplus(amrfinder_by_sample[sample])
        rf_genes = parse_resfinder(resfinder_by_sample[sample])
        rg_genes = parse_rgi(rgi_by_sample[sample])

        union_genes = af_genes | rf_genes | rg_genes
        per_sample_genes[sample] = union_genes

        for gene in union_genes:
            n_tools = sum([gene in af_genes, gene in rf_genes, gene in rg_genes])
            concordance_rows.append({
                "sample": sample, "gene": gene,
                "in_amrfinderplus": gene in af_genes,
                "in_resfinder": gene in rf_genes,
                "in_rgi_card": gene in rg_genes,
                "n_tools_detected": n_tools,
            })

    all_genes = sorted({g for genes in per_sample_genes.values() for g in genes})
    matrix = pd.DataFrame(0, index=samples, columns=all_genes)
    for sample, genes in per_sample_genes.items():
        matrix.loc[sample, list(genes)] = 1

    matrix.index.name = "sample"
    matrix.to_csv(snakemake.output.matrix)

    pd.DataFrame(concordance_rows).to_csv(snakemake.output.concordance, index=False)
    print(f"Matrix built: {matrix.shape[0]} samples x {matrix.shape[1]} genes")


if __name__ == "__main__":
    main()