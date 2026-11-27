# With pileup.filter_threshold set, every sample uses the same call threshold.
# Otherwise modkit estimates one per sample, which can bias comparisons.
rule runModKit:
    input:
        bam=RESULTS + "/ubamMap/{sample}.bam",
        ref=REF_TX,
    output:
        bedMethyl=temp(RESULTS + "/bedMethyl/{sample}_m6a.bedMethyl"),
    threads: config["threads"]
    params:
        threshold=PILEUP_THRESHOLD_ARGS,
    conda:
        "../envs/modkit.yaml"
    shell:
        "modkit pileup --header -t {threads} --ref {input.ref} {params.threshold} {input.bam} {output.bedMethyl}"


rule sort:
    input:
        bedMethyl=RESULTS + "/bedMethyl/{sample}_m6a.bedMethyl",
    output:
        bedSorted=temp(RESULTS + "/bedMethyl/{sample}_mod.sorted.bed"),
    threads: config["threads"]
    conda:
        "../envs/coreutils.yaml"
    # LC_ALL=C: byte order on every machine, which also keeps modkit's "#" header line first.
    shell:"""
        LC_ALL=C sort --parallel={threads} -k1,1 -k2,2n -k6,6 {input.bedMethyl} > {output.bedSorted}
    """


rule processBedMethyl:
    input:
        modBed=RESULTS + "/bedMethyl/{sample}_mod.sorted.bed",
    output:
        zipBed=RESULTS + "/bedMethyl/{sample}_mod.sorted.bed.gz",
        tbi=RESULTS + "/bedMethyl/{sample}_mod.sorted.bed.gz.tbi",
    conda:
        "../envs/modkit.yaml"
    threads: config["threads"]
    shell:"""
        bgzip -@ {threads} -c {input.modBed} > {output.zipBed};
        tabix -p bed {output.zipBed}
    """
