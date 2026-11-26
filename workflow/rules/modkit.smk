rule runModKit:
    input:
        bam=RESULTS + "/ubamMap/{sample}.bam",
    output:
        bedMethyl=temp(RESULTS + "/bedMethyl/{sample}_m6a.bedMethyl"),
    threads: config["threads"]
    params:
        pfx=RESULTS + "/bedMethyl/{sample}_m6a",
        ref=REF_TX,
    conda:
        "../envs/modkit.yaml"
    shell:
        "modkit pileup --header -t {threads} --ref {params.ref} --prefix {params.pfx} {input.bam} {output.bedMethyl}"


rule sort:
    input:
        bedMethyl=RESULTS + "/bedMethyl/{sample}_m6a.bedMethyl",
    output:
        bedSorted=temp(RESULTS + "/bedMethyl/{sample}_mod.sorted.bed"),
    threads: config["threads"]
    conda:
        "../envs/coreutils.yaml"
    shell:"""
        sort --parallel={threads} -k1,1 -k2,2n -k6,6 {input.bedMethyl} > {output.bedSorted}
    """


rule processBedMethyl:
    input:
        modBed=RESULTS + "/bedMethyl/{sample}_mod.sorted.bed",
    output:
        zipBed=RESULTS + "/bedMethyl/{sample}_mod.sorted.bed.gz",
    conda:
        "../envs/modkit.yaml"
    threads: config["threads"]
    shell:"""
        bgzip -@ {threads} --force -k {input.modBed};
        tabix -p bed {output.zipBed}
    """
