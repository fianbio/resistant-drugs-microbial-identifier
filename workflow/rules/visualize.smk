
rule visualize:
    input:
        matrix="results/matrices/amr_presence_absence.csv",
        metadata=config["metadata"]
    output:
        heatmap="results/figures/amr_heatmap.png",
        barplot="results/figures/mdr_barplot.png",
        network="results/figures/amr_network.png"
    script:
        "../../scripts/visualize.py"