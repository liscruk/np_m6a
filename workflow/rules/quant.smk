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
    shell:
        """
        oarfish --reads {input.reads} --index {input.index} --seq-tech {params.seq_tech} \
            --strand-filter fw -j {threads} -o {params.prefix} > {log} 2>&1
        """
