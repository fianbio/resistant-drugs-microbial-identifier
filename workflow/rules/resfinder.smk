
"""
AMR gene detection using ResFinder (acquired resistance genes).
"""

rule resfinder:
    input:
        "data/raw_genomes/{sample}.fasta"
    output:
        "results/amr/resfinder/{sample}/ResFinder_results_tab.txt"
    log:
        "logs/amr/resfinder_{sample}.log"
    params:
        db="/home/oktafiansuryo0/resfinder_db/resfinder_db"
    shell:
        """
        mkdir -p logs/amr
        conda run -n resfinder_env python -m resfinder -ifa {input} \
            -o results/amr/resfinder/{wildcards.sample} \
            -db_res {params.db} \
            --acquired > {log} 2>&1
        """