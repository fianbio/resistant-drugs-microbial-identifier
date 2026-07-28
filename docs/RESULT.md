# Results & Interpretation

## 1. Dataset Overview

15 *Escherichia coli* genome assemblies were analyzed, all sourced from
Indonesia. The dataset comprises two host groups: **9 human-associated
isolates** (from stool/rectal swabs, including two samples explicitly
labeled `worker_stool` — likely collected from individuals working in
close contact with livestock) and **6 chicken-associated isolates**
(cloacal swabs). Isolates span 2024–2025, with the majority (13/15)
collected in 2025.

All 15 assemblies passed QC filtering (QUAST): N50 ranging from
69,279 bp to 4,512,954 bp (2 complete single-contig assemblies, 13
draft assemblies with 91–260 contigs), well above the minimum
threshold (30 kb) applied in this pipeline.

## 2. AMR Gene Detection: Cross-Validated Across Three Databases

AMR genes were detected using three independent tools/databases
(AMRFinderPlus, ResFinder, RGI/CARD) and combined into a single
presence/absence matrix after harmonizing gene nomenclature and
filtering for high-confidence hits (RGI: Perfect/Strict cut-off,
protein homolog model only, ≥80% identity — see Limitations for why
these filters were necessary).

**65 unique acquired AMR genes** were identified across the 15
isolates, spanning at least 8 antibiotic classes: beta-lactams
(multiple `TEM` and `CTX-M-15` variants), aminoglycosides (`aadA`
variants, `aac(3)-IId`, `aph` variants), quinolones (`qnrS1`),
sulfonamides (`sul1/2/3`), tetracyclines (`tet(A)`), macrolides
(`mph(A)`), trimethoprim (`dfrA` variants), and lincosamides
(`lnu(F)`).

## 3. A Clear Bimodal Resistance Pattern — Strongly Associated with Host

Gene burden per isolate showed a striking bimodal distribution:

- **5 isolates were entirely pan-susceptible** (0 acquired AMR genes
  detected by any of the three tools): GCA_044647535.1,
  GCA_044647545.1, GCA_047585265.1, GCA_047585995.1, GCA_047586055.1
  — **all five are human-associated isolates**.
- **10 isolates carried substantial AMR gene burdens**, from 5 to 35
  genes. Notably, **all 6 chicken-associated isolates carried at
  least 9 AMR genes** (range: 9–35), meaning every single
  chicken-sourced isolate in this dataset showed some degree of
  acquired resistance, while only 4 of 9 (44%) human-sourced isolates
  did.
- The two isolates with the highest gene burden (GCA_047586145.1: 35
  genes; GCA_047586035.1: 26 genes, chicken and human respectively)
  each carried genes conferring resistance to 7+ antibiotic classes
  simultaneously — meeting a practical definition of multidrug
  resistance (MDR).

This directional pattern — 100% of chicken isolates vs. 44% of human
isolates carrying acquired AMR genes — is consistent with a
hypothesis of antimicrobial use in poultry production selecting for
resistant *E. coli* populations. However, this pattern **did not
reach statistical significance after multiple-testing correction**
(see Section 5) and should be treated as a suggestive observation
from a small, non-random sample rather than a confirmed
epidemiological finding.

## 4. Gene Co-occurrence Suggests Shared Genetic Elements

The co-occurrence network (min. 3 shared isolates) revealed a tightly
interconnected cluster of genes — `qnrS1`, `sul1/2/3`, multiple `TEM`
beta-lactamase variants, `tet(A)`, and `aadA` variants — that
consistently appear together across isolates. This pattern is
consistent with (though not proof of) co-localization on a shared
mobile genetic element such as a plasmid or integron, since genes
that travel together on the same DNA molecule tend to be gained or
lost as a unit. A second, smaller, disconnected cluster
(`aac(3)-IId`, `mdtO`/`mrx`, `mph(A)`) appeared independently,
suggesting a distinct genetic context.

**Note on limitation:** this project did not perform plasmid
replicon typing (PlasmidFinder) or contig-level plasmid/chromosome
classification (MOB-suite), so this co-localization hypothesis is
inferred from statistical co-occurrence alone, not confirmed by
direct genomic evidence. This is a natural next step (see
Limitations).

## 5. Statistical Association with Metadata: No Significant Findings
   After Multiple-Testing Correction

Fisher's exact tests were run for 280 gene-metadata associations
(host, source). After Benjamini-Hochberg FDR correction, **no
association reached statistical significance (FDR < 0.05)**.

The lowest raw p-values (p ≈ 0.04, before correction) were observed
for:
- `qnrS1` and isolation source "cloacae" (5/7 present vs. 2/8)
- `aac(3)-IId` and host "chicken" (3/3 present vs. 0/12)

These, along with the broader chicken-vs-human gene burden pattern
described in Section 3, are reported as **suggestive, not
statistically confirmed** patterns. This null result after correction
is an honest and expected outcome given the small sample size (n=15,
6 chicken vs. 9 human) tested against 280 hypotheses simultaneously —
not a failure of the analysis. A larger, ideally randomly-sampled
cohort (n=50–100 per host group) would be needed to reach adequate
statistical power for this type of comparison.

## 6. One Health Implications

This dataset offers a small but concrete illustration of the One
Health framework in action: two of the human isolates were explicitly
labeled `worker_stool`, suggesting they were collected from
individuals in occupational contact with poultry — a population of
direct interest for AMR surveillance at the animal-human interface.
While every chicken isolate in this sample carried acquired AMR
genes, the majority of human isolates (including both worker_stool
samples) did not, which — within the limits of this small,
non-representative sample — does not show clear evidence of
resistant *E. coli* transmission from poultry to the sampled human
population. This should not be read as evidence against such
transmission risk in general; rather, it illustrates why larger,
purpose-designed surveillance (with matched farm-worker and
poultry-flock sampling, plus phylogenetic and plasmid analysis to
trace strain relatedness) is needed to properly evaluate this
pathway, which is exactly the kind of question integrated genomic
surveillance is designed to answer.

## 7. Limitations

- **Sample size (n=15, 6 chicken vs. 9 human)** limits statistical
  power; the host-associated gene burden pattern in Section 3 should
  be considered exploratory, not confirmatory.
- **Non-random sampling**: isolates were not collected as part of a
  matched case-control or paired farm/worker surveillance design, so
  host comparisons may be confounded by unmeasured factors (e.g.
  differences in isolate collection time or facility).
- **Plasmid vs. chromosome location** was not directly determined
  (would require PlasmidFinder + MOB-suite on assemblies, or
  long-read sequencing for conclusive resolution).
- **RGI required substantial post-hoc filtering** to exclude
  intrinsic chromosomal efflux systems (e.g. AcrAB-TolC, EmrE, MdfA)
  and low-identity spurious hits (e.g. an initial `vanG` hit at 39.5%
  identity was excluded via an 80% identity threshold) — a reminder
  that raw tool output requires biological sanity-checking, not
  blind trust.
- **Phylogenetic context was not established** in this iteration
  (see `docs/PROJECT_PLAN.md` for the Mashtree-based approach
  originally planned); without it, we cannot distinguish clonal
  spread of a resistant lineage from independent horizontal
  acquisition across unrelated isolates, nor confirm whether the
  worker_stool isolates are phylogenetically related to the chicken
  isolates in this dataset.