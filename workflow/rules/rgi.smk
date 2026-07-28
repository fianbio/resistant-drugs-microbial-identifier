
"""
AMR gene detection using RGI (CARD database).
"""

rule rgi:
    input:
        "data/raw_genomes/{sample}.fasta"
    output:
        "results/amr/rgi/{sample}.txt"
    log:
        "logs/amr/rgi_{sample}.log"
    threads: config["threads"]
    shell:
        """
        mkdir -p logs/amr
        conda run -n rgi_env rgi main -i {input} \
            -o results/amr/rgi/{wildcards.sample} \
            -t contig -n {threads} --local --clean > {log} 2>&1
        """