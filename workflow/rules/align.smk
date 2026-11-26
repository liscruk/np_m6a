# Remap against transcriptomic reference
rule reMap:
    input:
        uBam=get_input_bam,
    output:
        uBamMap=RESULTS + "/ubamMap/{sample}.bam",
    params:
        ref=REF_TX,
    threads: config["threads"]
    conda:
        "../envs/minimap.yaml"
    # Some good info for transcript mappings in ont data:
    # https://janbio.home.blog/2020/07/14/minimap2-transcriptome-mapping/
    # Some adjustments were made to make it usable for modBam
    shell:"""
        samtools fastq -TMM,ML {input.uBam} \
        | minimap2 -x map-ont --for-only -a -k12 -p 1 -t {threads} -y --secondary=no  {params.ref} - \
        | samtools sort -@ {threads} > {output.uBamMap};

        samtools index {output.uBamMap};
    """
