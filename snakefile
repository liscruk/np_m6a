import sys
import os

SAMPLES = list(config["samples"].keys())
RESULTS = config["results"]

print(SAMPLES)

rule all:
	input:
		expand(RESULTS+"/quantification/{sample}/quant.sf", sample = SAMPLES),
		expand(RESULTS+"/bedMethyl/{sample}_mod.sorted.bed.gz", sample = SAMPLES)


# Remap gainst transcriptomic reference
rule reMap:
	input:
		uBam = lambda wildcards: config["samples"][wildcards.sample]
	
	output:
		uBamMap = RESULTS+"/ubamMap/{sample}.bam"

	params:
		ref = config["ref_tx"]
	
	threads: config["threads"]

	conda:
		"minimap"
	# Some good info for transcript mappings in ont data:
	# https://janbio.home.blog/2020/07/14/minimap2-transcriptome-mapping/
	# Some adjustments were made to make it usable for modBam

	shell:'''
		samtools fastq -TMM,ML {input.uBam} \
		| minimap2 -x map-ont --for-only -a -k12 -p 1 -t {threads} -y --secondary=no  {params.ref} - \
		| samtools sort -@ {threads} > {output.uBamMap};

		samtools index {output.uBamMap};
		
	'''

rule salmonQuantCanonical:
	input:
		bam = RESULTS+"/ubamMap/{sample}.bam",
		trp = config["ref_tx"]
	output:
		trp_quant = RESULTS+"/quantification/{sample}/quant.sf"
	threads: 
		config["threads"]
	params:
		outDir = RESULTS+"/quantification/{sample}/",
	conda:
		"salmon"
	shell:
		"salmon quant --noErrorModel -p {threads} -l U -t {input.trp} -a {input.bam} -o {params.outDir}"

rule runModKit:
	input:
		bam = RESULTS+"/ubamMap/{sample}.bam"
	output:
		bedMethyl = temp(RESULTS+"/bedMethyl/{sample}_m6a.bedMethyl")
	threads:
		config["threads"]
	params:
		pfx = RESULTS+"/bedMethyl/{sample}_m6a",
		ref = config["ref_tx"]
	conda:
		"modkit"
	shell:
		"modkit pileup --header -t {threads} --ref {params.ref} --prefix {params.pfx} {input.bam} {output.bedMethyl}"

rule sort:
	input:
		bedMethyl = RESULTS+"/bedMethyl/{sample}_m6a.bedMethyl"
	output:
		bedSorted = temp(RESULTS+"/bedMethyl/{sample}_mod.sorted.bed")
	conda:
		"base"
	shell:"""
		gsort --parallel=5 -k1,1 -k2,2n -k6,6 {input.bedMethyl} > {output.bedSorted} 
	"""

rule processBedMethyl:
	input:
		modBed = RESULTS+"/bedMethyl/{sample}_mod.sorted.bed"

	output:
		zipBed = RESULTS+"/bedMethyl/{sample}_mod.sorted.bed.gz"

	conda:
		"modkit"

	threads:
		config["threads"]

	shell:"""
		bgzip -@ {threads} --force -k {input.modBed};
		tabix -p bed {output.zipBed}
	"""



