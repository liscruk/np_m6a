"""Merge per-sample oarfish quantifications into transcript- and gene-level matrices.

TPM is read-based: TPM = num_reads / sum(num_reads) * 1e6. A direct-RNA read
samples one transcript molecule whatever the transcript's length, so counts are
not divided by length. Gene TPM is the sum of its transcripts' TPM.

Genes come from the tx2gene table or GENCODE names, see transcript_annotation.py.
"""

import sys

import pandas as pd

from transcript_annotation import annotate

sys.stderr = open(snakemake.log[0], "w")


def read_quants(paths, samples):
    """Return transcript names, lengths and a counts table with one column per sample."""
    names, lengths, counts = None, None, {}
    for sample, path in zip(samples, paths):
        quant = pd.read_csv(path, sep="\t", dtype={"tname": str})
        if names is None:
            names, lengths = quant["tname"], quant["len"]
        elif not quant["tname"].equals(names):
            raise ValueError(
                f"{path}: transcripts differ from {paths[0]}. "
                "All samples must be quantified against the same index."
            )
        counts[sample] = quant["num_reads"].to_numpy()
    return names, lengths, pd.DataFrame(counts)


def read_based_tpm(counts):
    totals = counts.sum()
    empty = totals.index[totals == 0].tolist()
    if empty:
        raise ValueError(f"No reads were assigned in samples {empty}; TPM is undefined")
    return counts / totals * 1e6


samples = list(snakemake.params.samples)
names, lengths, counts = read_quants(list(snakemake.input.quant), samples)

tx2gene = snakemake.input.tx2gene[0] if snakemake.input.tx2gene else None
annotation = annotate(names, tx2gene)
annotation.insert(len(annotation.columns), "length", lengths.to_numpy())

tpm = read_based_tpm(counts)

transcript_tpm = pd.concat([annotation, tpm], axis=1)
transcript_counts = pd.concat([annotation, counts], axis=1)

gene_keys = [column for column in ("gene_id", "gene_name") if column in annotation.columns]
gene_tpm = (
    pd.concat([annotation[gene_keys], tpm], axis=1)
    .groupby(gene_keys, sort=False, dropna=False)[samples]
    .sum()
    .reset_index()
)

transcript_tpm.to_csv(snakemake.output.tpm_transcripts, index=False, float_format="%.8g")
gene_tpm.to_csv(snakemake.output.tpm_genes, index=False, float_format="%.8g")
# Same precision as the TPM matrices, so small EM fractions are not printed as 0.0000
transcript_counts.to_csv(snakemake.output.counts_transcripts, index=False, float_format="%.8g")

print(
    f"{len(samples)} samples, {len(transcript_tpm)} transcripts, {len(gene_tpm)} genes",
    file=sys.stderr,
)
