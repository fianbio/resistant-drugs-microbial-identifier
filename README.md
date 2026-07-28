

# Genomic Surveillance of Antimicrobial Resistance (AMR) in *Escherichia coli* 
### Human (including farm-worker) and Poultry Isolates from Indonesia

## 1. Background

Antimicrobial use in poultry production is a major driver of the emergence and spread of multidrug-resistant (MDR) *E. coli* — a bacterium that moves between animals, food products, and humans. Understanding which resistance genes are present, whether they differ between poultry and human-associated isolates, and how they are genetically organized (e.g. co-occurring on shared mobile elements) is central to the **One Health** framework for AMR surveillance.

This project performs a comparative genomic analysis of 15 publicly available *E. coli* genome assemblies from Indonesia — 6 poultry (cloacal swab) and 9 human isolates (including two explicitly labeled as poultry-worker stool samples) — to characterize their AMR gene content and its association with host source.

## 2. Research Questions

1. Which AMR genes are most prevalent among poultry- and 
   human-associated *E. coli* isolates in this dataset?
2. Does AMR gene burden differ between poultry and human-sourced
   isolates?
3. Do co-occurring AMR genes suggest shared mobile genetic elements
   (e.g. plasmids/integrons)?

## 3. Pipeline Overview

\`\`\`
Genome Assemblies (NCBI) + Isolate Metadata
                    │
                    ▼
        QC of Assemblies (QUAST) ──► filter low-quality genomes
                    │
     ┌──────────────┼──────────────┐
     ▼               ▼              ▼
 AMRFinderPlus    ResFinder       RGI (CARD)
     │               │              │
     └───────────────┴──────────────┘
                    │
                    ▼
   Presence/Absence Matrix + Gene Nomenclature Harmonization
                    │
     ┌──────────────┼──────────────┐
     ▼               ▼              ▼
Gene Frequency   Fisher's Exact   Gene Co-occurrence
& MDR Profiling  Test (vs host)   Network
     │               │              │
     └───────────────┴──────────────┘
                    │
                    ▼
    Visualization (Heatmap, Barplot, Co-occurrence Network)
                    │
                    ▼
              Interpretation (docs/RESULTS.md)
\`\`\`

## 4. Key Findings

See [`docs/RESULTS.md`](docs/RESULTS.md) for full interpretation. Summary: 65 unique AMR genes were identified across 15 isolates via cross-validation of 3 tools (AMRFinderPlus, ResFinder, RGI/CARD). All 6 poultry isolates carried acquired AMR genes (9–35 genes each), while 5 of 9 human isolates were entirely pan-susceptible — a suggestive but not statistically significant pattern (Fisher's exact test, FDR-corrected).

![AMR heatmap](results/figures/amr_heatmap.png)

## 5. Repository Structure

\`\`\`
amr-zoonotic-surveillance/
├── README.md
├── environment.yml # Conda environment (core tools)
├── config/
│ └── config.yaml # Sample list, paths, QC thresholds
├── workflow/
│ ├── Snakefile # Main pipeline entry point
│ └── rules/ # One .smk file per pipeline stage
├── data/
│ ├── raw_genomes/ # Downloaded FASTA assemblies (gitignored)
│ └── metadata/ # Isolate metadata (host, country, year, source)
├── scripts/ # Python analysis scripts called by Snakemake
├── results/ # Pipeline outputs (matrices, stats, figures)
└── docs/
├── PROJECT_PLAN.md # Phase-by-phase build roadmap
└── RESULTS.md # Full results & interpretation
\`\`\`

## 6. Tools Used

| Stage | Tool | Environment |
|---|---|---|
| Assembly QC | QUAST | `quast_env` (separate due to dependency conflicts) |
| AMR detection | AMRFinderPlus | `amrfinder_env` |
| AMR detection | ResFinder | `resfinder_env` |
| AMR detection | RGI (CARD) | `rgi_env` |
| Workflow mgmt | Snakemake | `amr-surveillance` (main env) |
| Analysis/Viz | pandas, scipy, statsmodels, seaborn, matplotlib, networkx | `amr-surveillance` |

**Note:** each AMR/QC tool runs in its own conda environment (called
via `conda run` from within Snakemake rules) due to dependency
conflicts encountered during setup — a common situation in
bioinformatics tooling. See `docs/PROJECT_PLAN.md` for details.

## 7. How to Run

```bash
# 1. Create the main environment
conda env create -f environment.yml
conda activate amr-surveillance

# 2. Create tool-specific environments (see docs/PROJECT_PLAN.md)
conda create -n quast_env -c bioconda -c conda-forge quast -y
conda create -n amrfinder_env -c bioconda -c conda-forge ncbi-amrfinderplus -y
conda create -n resfinder_env python=3.10 -y
conda create -n rgi_env -c bioconda -c conda-forge rgi -y
# (see PROJECT_PLAN.md for database setup for each tool)

# 3. Configure sample list and metadata
#    Edit config/config.yaml and data/metadata/isolate_metadata.csv

# 4. Run the pipeline
snakemake -s workflow/Snakefile --cores 2 -n   # dry-run first
snakemake -s workflow/Snakefile --cores 2

# 5. Explore results in results/ and docs/RESULTS.md
```

## 8. Limitations

- Plasmid vs. chromosome assignment was not performed in this
  iteration (would require PlasmidFinder + MOB-suite).
- Phylogenetic analysis was not performed; gene co-occurrence
  patterns are statistical, not confirmed by strain relatedness.
- Sample size (n=15) limits statistical power for host-association
  testing — see `docs/RESULTS.md` Section 5 for details.

Full discussion in [`docs/RESULTS.md`](docs/RESULTS.md).