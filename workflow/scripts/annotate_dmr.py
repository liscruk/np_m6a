"""Add gene annotation and Benjamini-Hochberg q-values to modkit dmr pair output.

modkit's columns are kept unchanged, in name, order and text. New columns are
appended on the right:
  - map_qvalue, and balanced_map_qvalue when replicates were given: BH-adjusted
    map_pvalue and balanced_map_pvalue across all tested sites of the contrast.
    Region mode has no p-values, so these columns are absent.
  - transcript and gene annotation, see transcript_annotation.py.

The first three columns stay #chrom, start and end, so the file is still BED-like.
"""

import sys

import numpy as np
import pandas as pd

from transcript_annotation import annotate

sys.stderr = open(snakemake.log[0], "w")

PVALUE_COLUMNS = {"map_pvalue": "map_qvalue", "balanced_map_pvalue": "balanced_map_qvalue"}
FDR = 0.05


def bh_adjust(pvalues):
    """Benjamini-Hochberg q-values. Missing p-values stay missing and are not counted."""
    p = pd.to_numeric(pvalues, errors="coerce").to_numpy(dtype=float)
    q = np.full(p.shape, np.nan)
    tested = ~np.isnan(p)
    n = int(tested.sum())
    if n:
        order = np.argsort(p[tested])
        scaled = p[tested][order] * n / np.arange(1, n + 1)
        monotone = np.minimum.accumulate(scaled[::-1])[::-1]
        adjusted = np.empty(n)
        adjusted[order] = np.minimum(monotone, 1.0)
        q[tested] = adjusted
    return q


dmr = pd.read_csv(snakemake.input.dmr, sep="\t", dtype=str, keep_default_na=False)
chrom = dmr.columns[0]
if chrom.lstrip("#") != "chrom":
    raise ValueError(f"{snakemake.input.dmr}: expected a modkit header, found {chrom!r} first")

for pvalue, qvalue in PVALUE_COLUMNS.items():
    if pvalue in dmr.columns:
        dmr[qvalue] = bh_adjust(dmr[pvalue])

# Annotate each transcript once, then spread to its sites
transcripts = pd.Series(dmr[chrom].unique(), dtype=str)
tx2gene = snakemake.input.tx2gene[0] if snakemake.input.tx2gene else None
annotation = annotate(transcripts, tx2gene).set_axis(transcripts)
annotation = annotation.reindex(dmr[chrom]).reset_index(drop=True)

annotated = pd.concat([dmr, annotation], axis=1)
annotated.to_csv(snakemake.output.annotated, sep="\t", index=False)

print(f"{len(annotated)} rows over {len(transcripts)} transcripts", file=sys.stderr)
if "map_qvalue" in annotated.columns:
    significant = annotated["map_qvalue"] < FDR
    effect = pd.to_numeric(annotated["effect_size"], errors="coerce")
    print(
        f"map_qvalue < {FDR}: {int(significant.sum())} sites "
        f"({int((significant & (effect > 0)).sum())} higher in treated, "
        f"{int((significant & (effect < 0)).sum())} lower)",
        file=sys.stderr,
    )
else:
    print("No map_pvalue column (region mode), so no q-values were added", file=sys.stderr)
