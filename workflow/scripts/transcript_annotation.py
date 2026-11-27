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


def non_gencode(names):
    """Names that are not GENCODE FASTA headers (ENST...|ENSG...|... with 8 fields)."""
    fields = names.str.split("|")
    gencode = (fields.str.len() >= 8) & fields.str[0].str.startswith("ENS")
    return names[~gencode]


def annotate_gencode(names):
    fields = names.str.split("|")
    return pd.DataFrame({column: fields.str[i] for column, i in GENCODE_FIELDS.items()})


def annotate_tx2gene(names, path):
    # keep_default_na=False: names such as "NA", "None" or "nan" stay text, so they
    # cannot silently pool transcripts into one gene with an empty ID.
    table = pd.read_csv(
        path, sep="\t", header=None, dtype=str, comment="#", keep_default_na=False
    )
    if table.shape[1] < 2:
        raise ValueError(f"{path}: expected at least two tab-separated columns (transcript, gene)")
    # Short rows still give NaN; treat them as empty.
    table = table.iloc[:, :3].fillna("")
    table.columns = ["transcript_id", "gene_id", "gene_name"][: table.shape[1]]

    no_gene = table.loc[table["gene_id"] == "", "transcript_id"]
    if len(no_gene):
        raise ValueError(
            f"{path}: {len(no_gene)} transcripts have an empty gene, e.g. {list(no_gene[:5])}"
        )
    if "gene_name" in table.columns:
        # A gene with two names would be written as two rows with its TPM split.
        names_per_gene = table.groupby("gene_id")["gene_name"].nunique()
        conflicting = names_per_gene.index[names_per_gene > 1]
        if len(conflicting):
            raise ValueError(
                f"{path}: {len(conflicting)} genes have more than one gene_name, "
                f"e.g. {list(conflicting[:5])}"
            )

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
    odd = non_gencode(names)
    if odd.empty:
        return annotate_gencode(names)
    raise ValueError(
        f"{len(odd)} of {len(names)} transcript names are not GENCODE-style, "
        f"e.g. {list(odd[:3])}. Set reference.tx2gene in the project config to a TSV of "
        "transcript<TAB>gene listing every name exactly as in the FASTA."
    )
