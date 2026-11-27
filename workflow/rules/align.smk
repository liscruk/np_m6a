# Remap against transcriptomic reference
rule reMap:
    input:
        uBam=get_input_bam,
        # An input, not a param: replacing the FASTA reruns the mapping.
        ref=REF_TX,
    output:
        uBamMap=RESULTS + "/ubamMap/{sample}.bam",
    threads: config["threads"]
    conda:
        "../envs/minimap.yaml"
    # Some good info for transcript mappings in ont data:
    # https://janbio.home.blog/2020/07/14/minimap2-transcriptome-mapping/
    # Some adjustments were made to make it usable for modBam:
    # -T MM,ML,MN + minimap2 -y carry the modification tags into the alignments.
    # MN records the read length MM/ML refer to, so modkit can detect clipped reads.
    # -Y soft-clips supplementary alignments; hard clipping would shorten SEQ and
    # leave MM/ML pointing at the wrong bases.
    # rm -f: samtools sort -o names its temp files after the output, and leftovers
    # from an interrupted run would make the rerun fail with "File exists".
    shell:"""
        rm -f {output.uBamMap}.tmp.*.bam
        samtools fastq -TMM,ML,MN {input.uBam} \
        | minimap2 -x map-ont --for-only -a -k12 -p 1 -t {threads} -y -Y --secondary=no  {input.ref} - \
        | samtools sort -@ {threads} -o {output.uBamMap} -;

        samtools index {output.uBamMap};
    """
