"""Gene annotation for transcript names, shared by the quantification and DMR scripts.

Gene assignment comes from, in order:
  1. the reference.tx2gene table, if configured (transcript<TAB>gene[<TAB>gene_name])
  2. GENCODE-style FASTA names (ENST...|ENSG...|...|transcript_name|gene_name|length|biotype|)

Snakemake puts the folder of a local script on sys.path, so scripts next to this
file can import it.
"""

import pandas as pd

# Fields of a GENCODE transcript FASTA header, split on "|"
GENCODE_FIELDS = {"transcript_id": 0, "gene_id": 1, "transcript_name": 4, "gene_name": 5, "biotype": 7}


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
            f"{path}: {len(missing)} transcripts have no gene, e.g. {list(missing[:5])}"
        )
    return pd.DataFrame({"transcript_id": names}).merge(table, on="transcript_id", how="left")


def annotate(names, tx2gene=None):
    """Return one annotation row per transcript name, in the order given."""
    names = pd.Series(names, dtype=str).reset_index(drop=True)
    if tx2gene:
        return annotate_tx2gene(names, tx2gene)
    if is_gencode(names):
        return annotate_gencode(names)
    raise ValueError(
        f"Cannot tell genes from transcript names such as {list(names[:3])}. "
        "Set reference.tx2gene in the project config to a TSV of transcript<TAB>gene."
    )
