# Differential m6A for each contrast with modkit dmr pair.
#
# Treated samples go to -a and control samples to -b. modkit reports
# effect_size as A minus B, so a positive effect size means more m6A in the
# treated condition, and the a_* columns describe the treated samples.
#
# Without dmr.regions, every site is tested on its own (single-site mode, with
# MAP-based p-values). With dmr.regions, samples are pooled and each region gets
# a score and effect size, but no p-value.

BEDMETHYL = RESULTS + "/bedMethyl/{sample}_mod.sorted.bed.gz"


def dmr_inputs(wildcards):
    """bedMethyl files and their tabix indexes for both groups of a contrast."""
    inputs = {}
    for group, samples in CONTRAST_SAMPLES[wildcards.contrast].items():
        beds = [BEDMETHYL.format(sample=sample) for sample in samples]
        inputs[group] = beds
        inputs[group + "_tbi"] = [bed + ".tbi" for bed in beds]
    return inputs


def sample_flags(flag, paths):
    """Repeat a flag per file, e.g. -a t1.bed.gz -a t2.bed.gz, keeping replicate order."""
    return " ".join(f"{flag} {path}" for path in paths)


rule dmrPair:
    input:
        unpack(dmr_inputs),
        ref=REF_TX,
        regions=[DMR_REGIONS] if DMR_REGIONS else [],
    output:
        dmr=RESULTS + "/dmr/{contrast}.tsv",
    log:
        RESULTS + "/logs/dmr/{contrast}.log",
    params:
        treated=lambda wildcards, input: sample_flags("-a", input.treated),
        control=lambda wildcards, input: sample_flags("-b", input.control),
        regions=lambda wildcards, input: (
            f"--regions-bed {input.regions}" if input.regions else ""
        ),
        min_coverage=DMR_MIN_COVERAGE,
    threads: config["threads"]
    conda:
        "../envs/modkit.yaml"
    shell:
        """
        modkit dmr pair {params.treated} {params.control} {params.regions} \
            --ref {input.ref} --base A --header \
            --min-valid-coverage {params.min_coverage} \
            --threads {threads} --suppress-progress \
            --out-path {output.dmr} --log-filepath {log}
        """


# Adds gene annotation and Benjamini-Hochberg q-values. Keeps modkit's columns
# and their names unchanged.
rule annotateDmr:
    input:
        dmr=RESULTS + "/dmr/{contrast}.tsv",
        tx2gene=[TX2GENE] if TX2GENE else [],
    output:
        annotated=RESULTS + "/dmr/{contrast}.annotated.tsv",
    log:
        RESULTS + "/logs/annotateDmr/{contrast}.log",
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/annotate_dmr.py"
