

"""
AMR gene detection using AMRFinderPlus.
"""

rule amrfinderplus:
    input:
        "data/raw_genomes/{sample}.fasta"
    output:
        "results/amr/amrfinderplus/{sample}.tsv"
    log:
        "logs/amr/amrfinderplus_{sample}.log"
    threads: config["threads"]
    shell:
        """
        mkdir -p logs/amr
        conda run -n amrfinder_env amrfinder -n {input} --threads {threads} \
            -o {output} > {log} 2>&1
        """