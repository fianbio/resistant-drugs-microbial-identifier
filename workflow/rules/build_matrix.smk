
rule build_amr_matrix:
    input:
        amrfinder=expand("results/amr/amrfinderplus/{sample}.tsv", sample=SAMPLES),
        resfinder=expand("results/amr/resfinder/{sample}/ResFinder_results_tab.txt", sample=SAMPLES),
        rgi=expand("results/amr/rgi/{sample}.txt", sample=SAMPLES)
    output:
        matrix="results/matrices/amr_presence_absence.csv",
        concordance="results/matrices/tool_concordance.csv"
    script:
        "../../scripts/build_amr_matrix.py"