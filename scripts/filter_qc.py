"""
Filter genome assemblies based on QUAST QC metrics.
Dipanggil oleh Snakemake lewat `script:` directive — otomatis
punya akses ke objek `snakemake` untuk input/output/params.
"""

import pandas as pd
from pathlib import Path

passed_samples = []
qc_summary_rows = []

for report_path in snakemake.input.reports:
    # report_path formatnya: results/qc/{sample}/report.tsv
    sample = Path(report_path).parts[-2]

    df = pd.read_csv(report_path, sep="\t", index_col=0)
    metrics = df.iloc[:, 0]  # QUAST report.tsv cuma punya 1 kolom genom

    n50 = float(metrics.get("N50", 0))
    contigs = float(metrics.get("# contigs", 1e9))
    total_len = float(metrics.get("Total length", 0))

    passes = (
        n50 >= snakemake.params.min_n50
        and contigs <= snakemake.params.max_contigs
        and snakemake.params.min_len <= total_len <= snakemake.params.max_len
    )

    qc_summary_rows.append({
        "sample": sample, "N50": n50, "contigs": contigs,
        "total_length": total_len, "passed_qc": passes
    })

    if passes:
        passed_samples.append(sample)

pd.DataFrame(qc_summary_rows).to_csv("results/qc/qc_summary.csv", index=False)

with open(snakemake.output.passed, "w") as f:
    f.write("\n".join(passed_samples))

print(f"{len(passed_samples)}/{len(qc_summary_rows)} samples passed QC filters.")