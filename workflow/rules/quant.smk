rule salmonQuantCanonical:
    input:
        bam=RESULTS + "/ubamMap/{sample}.bam",
        trp=REF_TX,
    output:
        trp_quant=RESULTS + "/quantification/{sample}/quant.sf",
    threads: config["threads"]
    params:
        outDir=RESULTS + "/quantification/{sample}/",
    conda:
        "salmon"
    shell:
        "salmon quant --noErrorModel -p {threads} -l U -t {input.trp} -a {input.bam} -o {params.outDir}"
