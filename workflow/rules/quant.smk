# Transcript quantification with oarfish in raw-read mode.
#
# oarfish maps the reads itself (with secondary hits, which its EM needs to
# share multi-mapping reads between isoforms), so it reads the unaligned input
# BAM directly. The modkit BAM from reMap is coordinate-sorted and has no
# secondary alignments, so it is not suitable for quantification.

OARFISH_SEQ_TECH = "ont-drna"


# Build the mapping index once per project rather than once per sample.
rule oarfishIndex:
    input:
        ref=REF_TX,
    output:
        index=RESULTS + "/index/oarfish/transcriptome.idx",
    log:
        RESULTS + "/logs/oarfishIndex.log",
    params:
        seq_tech=OARFISH_SEQ_TECH,
    threads: config["threads"]
    conda:
        "../envs/oarfish.yaml"
    shell:
        """
        oarfish --only-index --annotated {input.ref} --seq-tech {params.seq_tech} \
            --index-out {output.index} -j {threads} > {log} 2>&1
        """


# --strand-filter fw keeps only sense hits, matching minimap2 --for-only in reMap.
rule oarfishQuant:
    input:
        reads=get_input_bam,
        index=RESULTS + "/index/oarfish/transcriptome.idx",
    output:
        quant=RESULTS + "/quantification/{sample}/{sample}.quant",
        meta=RESULTS + "/quantification/{sample}/{sample}.meta_info.json",
        ambig=RESULTS + "/quantification/{sample}/{sample}.ambig_info.tsv",
    log:
        RESULTS + "/logs/oarfishQuant/{sample}.log",
    params:
        prefix=RESULTS + "/quantification/{sample}/{sample}",
        seq_tech=OARFISH_SEQ_TECH,
    threads: max(2, config["threads"])
    conda:
        "../envs/oarfish.yaml"
    # oarfish --reads needs unaligned reads. In an aligned BAM, minus-strand reads
    # are stored reverse-complemented and --strand-filter fw would silently drop them.
    shell:
        """
        # Two steps, so a samtools failure stops the job instead of reading as "0 @SQ lines".
        header=$(samtools view -H {input.reads})
        n_sq=$(grep -c '^@SQ' <<< "$header" || true)
        if [ "$n_sq" -gt 0 ]; then
            echo "{input.reads} is aligned ($n_sq @SQ lines); oarfish --reads needs an unaligned modBAM" | tee {log} >&2
            exit 1
        fi
        oarfish --reads {input.reads} --index {input.index} --seq-tech {params.seq_tech} \
            --strand-filter fw -j {threads} -o {params.prefix} > {log} 2>&1
        """


# Read-based TPM (num_reads / total * 1e6) at transcript and gene level, plus
# the raw transcript counts, each as one matrix with a column per sample.
rule aggregateQuant:
    input:
        quant=expand(RESULTS + "/quantification/{sample}/{sample}.quant", sample=SAMPLES),
        tx2gene=[TX2GENE] if TX2GENE else [],
    output:
        tpm_transcripts=RESULTS + "/quantification/tpm_transcripts.csv",
        tpm_genes=RESULTS + "/quantification/tpm_genes.csv",
        counts_transcripts=RESULTS + "/quantification/counts_transcripts.csv",
    log:
        RESULTS + "/logs/aggregateQuant.log",
    params:
        samples=SAMPLES,
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/aggregate_quant.py"
