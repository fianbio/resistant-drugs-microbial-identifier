

"""
Test whether presence of each AMR gene is significantly associated
with isolate metadata variables (host, country, source) using
Fisher's exact test, with Benjamini-Hochberg FDR correction for
multiple testing.
"""

import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

matrix = pd.read_csv(snakemake.input.matrix, index_col="sample")
metadata = pd.read_csv(snakemake.input.metadata, index_col="accession")

# Align samples present in both matrix and metadata
common = matrix.index.intersection(metadata.index)
matrix = matrix.loc[common]
metadata = metadata.loc[common]

print(f"Samples aligned: {len(common)} / {len(matrix.index)} in matrix, "
      f"{len(metadata.index)} in metadata")

variables_to_test = ["host", "country", "source"]
results = []

for variable in variables_to_test:
    if variable not in metadata.columns:
        continue
    categories = metadata[variable].dropna().unique()

    for category in categories:
        in_category = metadata[variable] == category
        if in_category.sum() < 3 or (~in_category).sum() < 3:
            continue  # skip categories too small for meaningful test

        for gene in matrix.columns:
            gene_present = matrix[gene] == 1

            a = (gene_present & in_category).sum()
            b = (gene_present & ~in_category).sum()
            c = (~gene_present & in_category).sum()
            d = (~gene_present & ~in_category).sum()

            table = [[a, b], [c, d]]
            odds_ratio, p_value = fisher_exact(table)

            results.append({
                "variable": variable,
                "category": category,
                "gene": gene,
                "present_in_category": a,
                "present_in_other": b,
                "odds_ratio": odds_ratio,
                "p_value": p_value,
            })

results_df = pd.DataFrame(results)

if not results_df.empty:
    reject, fdr_pvals, _, _ = multipletests(results_df["p_value"], method="fdr_bh")
    results_df["fdr_pvalue"] = fdr_pvals
    results_df["significant_fdr_0.05"] = reject
    results_df = results_df.sort_values("fdr_pvalue")

results_df.to_csv(snakemake.output[0], index=False)
print(f"Tested {len(results_df)} gene-variable associations.")
if not results_df.empty:
    print(f"Significant (FDR<0.05): {results_df['significant_fdr_0.05'].sum()}")