
rule statistical_analysis:
    input:
        matrix="results/matrices/amr_presence_absence.csv",
        metadata=config["metadata"]
    output:
        "results/stats/fisher_test_results.csv"
    script:
        "../../scripts/statistical_analysis.py"