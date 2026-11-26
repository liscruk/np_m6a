"""Merge per-sample oarfish quantifications into transcript- and gene-level matrices.

TPM is read-based: TPM = num_reads / sum(num_reads) * 1e6. A direct-RNA read
samples one transcript molecule whatever the transcript's length, so counts are
not divided by length. Gene TPM is the sum of its transcripts' TPM.

Gene assignment comes from, in order:
  1. the reference.tx2gene table, if configured (transcript<TAB>gene[<TAB>gene_name])
  2. GENCODE-style FASTA names (ENST...|ENSG...|...|transcript_name|gene_name|length|biotype|)
"""

import sys

import pandas as pd

sys.stderr = open(snakemake.log[0], "w")

# Fields of a GENCODE transcript FASTA header, split on "|"
GENCODE_FIELDS = {"transcript_id": 0, "gene_id": 1, "transcript_name": 4, "gene_name": 5, "biotype": 7}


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


def is_gencode(names):
    fields = names.str.split("|")
    return bool((fields.str.len() >= 8).all() and fields.str[0].str.startswith("ENS").all())


def annotate_gencode(names):
    fields = names.str.split("|")
    return pd.DataFrame({column: fields.str[i] for column, i in GENCODE_FIELDS.items()})


def annotate_tx2gene(names, path):
    table = pd.read_csv(path, sep="\t", header=None, dtype=str, comment="#")
    if table.shape[1] < 2:
        raise ValueError(f"{path}: expected at least two tab-separated columns (transcript, gene)")
    table = table.iloc[:, :3]
    table.columns = ["transcript_id", "gene_id", "gene_name"][: table.shape[1]]

    duplicated = table["transcript_id"][table["transcript_id"].duplicated()]
    if len(duplicated):
        raise ValueError(f"{path}: transcripts listed more than once, e.g. {list(duplicated[:5])}")

    missing = names[~names.isin(table["transcript_id"])]
    if len(missing):
        raise ValueError(
            f"{path}: {len(missing)} quantified transcripts have no gene, e.g. {list(missing[:5])}"
        )
    return pd.DataFrame({"transcript_id": names}).merge(table, on="transcript_id", how="left")


def read_based_tpm(counts):
    totals = counts.sum()
    empty = totals.index[totals == 0].tolist()
    if empty:
        raise ValueError(f"No reads were assigned in samples {empty}; TPM is undefined")
    return counts / totals * 1e6


samples = list(snakemake.params.samples)
names, lengths, counts = read_quants(list(snakemake.input.quant), samples)

if snakemake.input.tx2gene:
    annotation = annotate_tx2gene(names, snakemake.input.tx2gene[0])
elif is_gencode(names):
    annotation = annotate_gencode(names)
else:
    raise ValueError(
        f"Cannot tell genes from transcript names such as {list(names[:3])}. "
        "Set reference.tx2gene in the project config to a TSV of transcript<TAB>gene."
    )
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
transcript_counts.to_csv(snakemake.output.counts_transcripts, index=False, float_format="%.4f")

print(
    f"{len(samples)} samples, {len(transcript_tpm)} transcripts, {len(gene_tpm)} genes",
    file=sys.stderr,
)
