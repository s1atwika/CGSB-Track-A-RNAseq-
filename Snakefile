# =============================================================================
# CGSB Assignment - Track A: RNA-seq differential expression in yeast
# WT vs snf2
# =============================================================================

import pandas as pd

configfile: "config.yaml"

samples = pd.read_csv(config["samples"], sep="\t").set_index("sample", drop=False)
SAMPLES = samples.index.tolist()
READS = config["reads_dir"].rstrip("/")

# =============================================================================
# TARGET FILES
# =============================================================================

rule all:
    input:
        "results/deseq2/de_results.tsv",
        "results/deseq2/volcano.pdf",
        "results/deseq2/pca.pdf",
        "results/multiqc/multiqc_report.html"

# =============================================================================
# STEP 1: FASTP
# =============================================================================

rule fastp:
    input:
        reads=lambda wc: f"{READS}/{samples.loc[wc.sample, 'fastq']}"
    output:
        trimmed="results/trimmed/{sample}.fastq.gz",
        json="results/trimmed/{sample}.fastp.json",
        html="results/trimmed/{sample}.fastp.html"
    params:
        qualified_quality=config["fastp"]["qualified_quality"],
        length_required=config["fastp"]["length_required"]
    threads: 2
    log:
        "logs/fastp/{sample}.log"
    conda:
        "envs/qc.yaml"
    shell:
        """
        fastp \
            -i {input.reads} \
            -o {output.trimmed} \
            -q {params.qualified_quality} \
            -l {params.length_required} \
            -j {output.json} \
            -h {output.html} \
            -w {threads} \
            &> {log}
        """

# =============================================================================
# STEP 2: SALMON INDEX
# =============================================================================

rule salmon_index:
    input:
        config["transcriptome"]
    output:
        directory("results/salmon_index")
    params:
        k=config["salmon"]["kmer"]
    threads: 4
    log:
        "logs/salmon_index.log"
    conda:
        "envs/salmon.yaml"
    shell:
        """
        salmon index \
            -t {input} \
            -i {output} \
            -k {params.k} \
            -p {threads} \
            &> {log}
        """

# =============================================================================
# STEP 3: SALMON QUANTIFICATION
# =============================================================================

rule salmon_quant:
    input:
        reads="results/trimmed/{sample}.fastq.gz",
        index="results/salmon_index"
    output:
        quant="results/salmon/{sample}/quant.sf",
        meta_info="results/salmon/{sample}/aux_info/meta_info.json"
    threads: 4
    log:
        "logs/salmon/{sample}.log"
    conda:
        "envs/salmon.yaml"
    shell:
        """
        salmon quant \
            -i {input.index} \
            -l A \
            -r {input.reads} \
            -p {threads} \
            --validateMappings \
            -o results/salmon/{wildcards.sample} \
            &> {log}
        """

# =============================================================================
# STEP 4: TRANSCRIPT-TO-GENE MAPPING
# =============================================================================

rule tx2gene:
    input:
        config["transcriptome"]
    output:
        "results/tx2gene.tsv"
    shell:
        r"""
        zcat {input} |
        grep '^>' |
        sed -E 's/^>(\S+).*gene:(\S+).*/\1\t\2/' \
        > {output}
        """

# =============================================================================
# STEP 5: DIFFERENTIAL EXPRESSION
# =============================================================================

rule deseq2:
    input:
        quants=expand(
            "results/salmon/{sample}/quant.sf",
            sample=SAMPLES
        ),
        tx2gene="results/tx2gene.tsv",
        samples=config["samples"]
    output:
        res="results/deseq2/de_results.tsv",
        volcano="results/deseq2/volcano.pdf",
        pca="results/deseq2/pca.pdf"
    params:
        padj=config["deseq2"]["padj"],
        lfc=config["deseq2"]["lfc_threshold"]
    log:
        "logs/deseq2.log"
    conda:
        "envs/deseq2.yaml"
    script:
        "scripts/deseq2.R"

# =============================================================================
# STEP 6: MULTIQC
# =============================================================================

rule multiqc:
    input:
        fastp=expand(
            "results/trimmed/{sample}.fastp.json",
            sample=SAMPLES
        ),
        salmon=expand(
            "results/salmon/{sample}/aux_info/meta_info.json",
            sample=SAMPLES
        )
    output:
        "results/multiqc/multiqc_report.html"
    log:
        "logs/multiqc.log"
    conda:
        "envs/qc.yaml"
    shell:
        """
        multiqc results/trimmed results/salmon \
            --outdir results/multiqc \
            --filename multiqc_report.html \
            --force \
            &> {log}
        """
