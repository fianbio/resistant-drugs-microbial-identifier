rule quast:
    input:
        "data/raw_genomes/{sample}.fasta"
    output:
        report="results/qc/{sample}/report.tsv"
    log:
        "logs/qc/{sample}.log"
    threads: config["threads"]
    shell:
        """
        mkdir -p logs/qc
        conda run -n quast_env quast.py {input} -o results/qc/{wildcards.sample} \
            --threads {threads} > {log} 2>&1
        """


rule filter_qc:
    input:
        reports=expand("results/qc/{sample}/report.tsv", sample=SAMPLES)
    output:
        passed="results/qc/samples_passed_qc.txt"
    params:
        min_n50=config["qc"]["min_n50"],
        max_contigs=config["qc"]["max_contigs"],
        min_len=config["qc"]["min_total_length"],
        max_len=config["qc"]["max_total_length"]
    script:
        "../../scripts/filter_qc.py"