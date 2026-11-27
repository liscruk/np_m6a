<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/np_m6a-logo-dark.svg">
    <img alt="np_m6a: m6A analysis for nanopore direct RNA" src="docs/logo/np_m6a-logo.svg" width="480">
  </picture>
</p>

<p align="center">
  <a href="https://snakemake.github.io"><img alt="Snakemake 8.25 or newer" src="https://img.shields.io/badge/snakemake-%E2%89%A58.25-039475"></a>
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-blue"></a>
</p>

A Snakemake workflow for nanopore direct-RNA sequencing. From Dorado modBAMs it produces
per-site m6A levels on the transcriptome and transcript- and gene-level expression.

> [!NOTE]
> The workflow is being restructured and has not yet been validated end to end on real data
> since the move to Oarfish. Planned work is listed in the [roadmap](#roadmap).

## Overview

```mermaid
flowchart LR
    bam[("modBAM<br/>with MM/ML tags")]
    ref[("transcriptome<br/>FASTA")]

    bam --> reMap["reMap<br/>samtools fastq + minimap2"]
    ref --> reMap
    reMap --> pileup["runModKit<br/>modkit pileup"]
    pileup --> sort["sort"]
    sort --> bgzip["processBedMethyl<br/>bgzip + tabix"]
    bgzip --> bed[/"m6A bedMethyl<br/>per sample"/]
    bed --> dmr["dmrPair<br/>modkit dmr pair<br/>per contrast"]
    ref --> dmr
    dmr --> annot["annotateDmr"]
    annot --> dmrout[/"differential m6A<br/>per contrast"/]

    ref --> index["oarfishIndex"]
    bam --> quant["oarfishQuant"]
    index --> quant
    quant --> agg["aggregateQuant"]
    agg --> matrices[/"TPM and count<br/>matrices"/]
```

Each sample's modBAM goes through two branches:

- **m6A:** reads are converted to FASTQ with their modification tags kept, aligned to the
  transcriptome with minimap2, and summarised per site with `modkit pileup`. The result is a
  sorted, bgzipped and tabix-indexed bedMethyl file.
- **Expression:** Oarfish maps the raw reads itself and quantifies transcripts. One script then
  merges all samples into TPM and count matrices.

For each entry in `contrasts`, the bedMethyl files of the two conditions are then compared with
`modkit dmr pair`, see [Differential m6A](#differential-m6a).

## Requirements

- [Snakemake](https://snakemake.github.io) 8.25 or newer, with conda. Every rule brings a
  pinned conda environment from `workflow/envs/`, created on the first run with `--use-conda`.
- **Input reads:** unaligned Dorado modBAMs (basecalled without `--reference`) with m6A calls
  in `MM`/`ML` tags, one BAM per sample. Oarfish reads them directly, and the workflow stops
  if a BAM has `@SQ` header lines. For
  runs with a folder of BAMs per barcode, see [Merging BAMs per barcode](#merging-bams-per-barcode).
- **Reference:** a transcriptome FASTA. GENCODE transcriptomes work as they are. Any other
  transcriptome needs a [`tx2gene`](#configuration) table: without it the expression matrices
  and annotated DMR tables cannot be built, and the run stops after the mapping and pileup.
  Paths in the config and sample sheet must not contain spaces.

## Quick start

Run all commands from the repository root.

```bash
git clone git@github.com:liscruk/np_m6a.git
```

```bash
cd np_m6a
```

Create a project from the templates:

```bash
mkdir -p projects/my_project
```

```bash
cp config/config.yaml config/samples.tsv projects/my_project/
```

Edit both files, and point `samples:` in the config to `projects/my_project/samples.tsv`.
Then check what will run:

```bash
snakemake --configfile projects/my_project/config.yaml --use-conda --cores 10 -n
```

Drop `-n` to run it. Without `--configfile`, the workflow stops and asks for one, so it never
falls back to the wrong dataset.

## Merging BAMs per barcode

MinKNOW and Dorado write many small BAMs per barcode, for example `bam_pass/barcode01/*.bam`.
The workflow takes one BAM per sample, so merge each barcode first with the helper in
[`tools/`](tools). It is not part of the workflow and only needs samtools in `PATH`:

```bash
tools/merge_barcode_ubams.sh -t 8 /data/run01/bam_pass /data/run01/merged
```

This writes `merged/barcode01.bam`, `merged/barcode02.bam`, … and `merged/merge_summary.tsv`,
with the absolute path, read counts and basecall models of each merged BAM. Only folders named
`barcode` plus a number are merged, so `unclassified/` and others are skipped. List the merged
BAMs in [`samples.tsv`](#samplestsv).

Modification calls are tags on each read (`MM`, `ML` and `MN`), and samtools copies them
unchanged, so merging cannot alter them. The script checks what can go wrong around the merge,
and writes nothing for a barcode that fails a check:

| Check | Catches |
|---|---|
| `samtools quickcheck` on every input | Truncated BAMs, for example from an interrupted run |
| One `modbase_models` value in the `@RG` lines | Files basecalled with different models, such as `m6A_DRACH` and all-context `m6A`. modkit would pool their calls and estimate one threshold for both. `-M` merges them anyway |
| Reads out equal reads in | Reads lost during the merge |
| Every read ID occurs once | The same reads basecalled twice. Dorado does not split direct-RNA reads, so a repeated ID is a duplicate. The error names the files that contain it |
| Reads carry `MM` tags | BAMs basecalled without `--modified-bases` |

Files with identical headers, such as those from one MinKNOW run, are joined with
`samtools cat`, which copies the compressed data as it is and is fast. Otherwise
`samtools merge -c -p` combines the headers. It keeps the read group of every run, and keeps
read groups with the same ID as one instead of renaming them, which would rewrite the `RG` tag
of every read.

A rerun skips barcodes that already have a merged BAM, so after fixing a failed barcode only
that one is merged. `-f` overwrites existing BAMs.

## Configuration

Each analysis is a folder under `projects/` with a `config.yaml` and a `samples.tsv`.
Templates are in [`config/`](config).

### `config.yaml`

| Key | Required | Description |
|---|---|---|
| `project` | yes | Short project name |
| `results` | yes | Output directory |
| `reference.transcriptome` | yes | Transcriptome FASTA for mapping, quantification and pileup |
| `reference.tx2gene` | for non-GENCODE references | Tab-separated `transcript`, `gene` and optional `gene_name`, no header. Lines starting with `#` and columns after the third are ignored. The first column must match the FASTA sequence names exactly (text before the first space, version suffix included), each transcript must appear once, every transcript needs a gene, and each gene can have only one `gene_name`. Relative paths start at the repository root |
| `reference.genome` | no | Matching genome FASTA, recorded for reference only |
| `samples` | yes | Path to the sample sheet, relative to the repository root |
| `contrasts` | no | Comparisons, each with `name`, `control` and `treated` conditions. Each one gets a [differential m6A](#differential-m6a) table |
| `pileup.filter_threshold` | no | One m6A call threshold (0–1) for all samples, passed to `modkit pileup --filter-threshold`. Without it, modkit estimates a threshold per sample. Recommended when `contrasts` are set |
| `dmr.min_valid_coverage` | no | Sites with fewer valid reads than this in a sample are left out of the test. Default 10 |
| `dmr.regions` | no | BED file of transcriptome regions. When set, sites are pooled and each region is compared instead of each site. Relative paths start at the repository root |
| `threads` | yes | Threads per multi-threaded job |

### `samples.tsv`

A tab-separated table with one header line and one row per sample. The header must be exactly
these five column names, in this order. Lines starting with `#` and empty lines are ignored.

| Column | Description |
|---|---|
| `sample` | Unique name, used in output file names. Letters, digits, `_`, `.` and `-`, starting with a letter or digit |
| `bam` | Path to the unaligned Dorado modBAM, ending in `.bam`. Each file can be listed only once. Prefer absolute paths; relative paths are read from the folder Snakemake runs in, normally the repository root |
| `condition` | Experimental condition, referenced by `contrasts`. Same characters as `sample`, and case matters: `WT` and `wt` are different conditions |
| `replicate` | Whole number starting at 1, used only once within a condition |
| `basecall_model` | `fast`, `hac` or `sup`. Recorded for reference, not used by any rule yet |

An example with two conditions and two replicates each:

```tsv
sample	bam	condition	replicate	basecall_model
# wild type
wt_1	/data/run01/wt_1.bam	WT	1	sup
wt_2	/data/run02/wt_2.bam	WT	2	sup
# METTL3 knockout
ko_1	/data/run01/ko_1.bam	KO	1	sup
ko_2	/data/run02/ko_2.bam	KO	2	sup
```

with a matching contrast in `config.yaml`:

```yaml
contrasts:
  - name: "ko_vs_wt"
    control: "WT"
    treated: "KO"
```

Things to keep in mind:

- **Columns are separated by tabs, not spaces.** Some editors turn tabs into spaces. If the
  workflow stops with "expected columns […], found […]" and the found list is a single long
  name, the separators are spaces.
- **One BAM per sample.** For a barcoded run, merge each barcode's BAMs with the
  [helper script](#merging-bams-per-barcode). If a sample was sequenced over several runs, merge
  its BAMs with `samtools merge -c -p merged.bam run1.bam run2.bam` and list the merged file.
- **Replicate numbers pair samples between conditions.** For per-replicate DMR results, modkit
  compares replicate 1 of the treated condition with replicate 1 of the control, and so on.
  When samples were prepared or sequenced in batches, give samples from the same batch the same
  replicate number. Otherwise the pairing is arbitrary, so rely on the pooled columns rather
  than `replicate_map_pvalues` and `replicate_effect_sizes`.
- **Every sample is processed,** whether or not its condition appears in a contrast. Conditions
  outside all contrasts still get bedMethyl files and expression values, but no DMR table.

### Validation

Before any job starts, the workflow checks the config and sample sheet against the schemas in
[`workflow/schemas/`](workflow/schemas) and stops with a clear message on:

- unknown or missing config keys
- missing or extra sample sheet columns, and rows of the wrong length
- duplicate sample names, duplicate BAM paths, or a condition and replicate used twice
- a contrast that names a condition missing from the sample sheet, or compares a condition with itself

It also warns, but still runs, when a contrast has a condition with a single sample, when the two
conditions have different numbers of samples, or when contrasts are set without a shared
`pileup.filter_threshold`.

### One reference per run

Each run maps against a single transcriptome. For mixed-species samples, such as host cells
infected with a pathogen, either separate the reads beforehand or create one project per
reference. Without separation, reads from conserved genes can map to the other species.

## Outputs

```text
<results>/
├── ubamMap/
│   └── {sample}.bam, .bai                 transcriptome alignments with MM/ML tags
├── bedMethyl/
│   └── {sample}_mod.sorted.bed.gz, .tbi   per-site m6A counts and levels
├── index/oarfish/
│   └── transcriptome.idx                  Oarfish mapping index, built once per project
├── quantification/
│   ├── {sample}/{sample}.quant            Oarfish estimates per transcript
│   ├── {sample}/{sample}.meta_info.json   run statistics
│   ├── {sample}/{sample}.ambig_info.tsv   read ambiguity per transcript
│   ├── tpm_transcripts.csv                TPM, one column per sample
│   ├── tpm_genes.csv                      TPM summed per gene
│   └── counts_transcripts.csv             estimated read counts
├── dmr/
│   ├── {contrast}.tsv                     modkit dmr pair output, unchanged
│   └── {contrast}.annotated.tsv           the same rows plus q-values and gene annotation
└── logs/                                  Oarfish, aggregation and DMR logs
```

The transcript matrices start with annotation columns. For GENCODE these are `transcript_id`,
`gene_id`, `transcript_name`, `gene_name`, `biotype` and `length`. With `tx2gene` they are
the table's columns plus `length`. The bedMethyl columns follow the
[modkit documentation](https://github.com/nanoporetech/modkit).

## Method notes

- **Two separate alignments.** modkit needs one coordinate-sorted alignment per read, so `reMap`
  uses minimap2 without secondary alignments. Oarfish needs the secondary alignments to share
  multi-mapping reads between isoforms, so it maps the raw reads itself with its `ont-drna`
  preset. Both keep forward-strand hits only, as expected for direct RNA.
- **Modification tags survive alignment.** `samtools fastq -T MM,ML,MN` writes the tags into the
  FASTQ header, and `minimap2 -y` copies them back into the alignments. `MN` records the read
  length that `MM`/`ML` refer to, so modkit can recognise a record whose sequence was clipped.
  `-Y` soft-clips supplementary alignments, so they keep the full read sequence. With minimap2's
  default hard clipping, their sequence would be shorter than the tags describe.
- **TPM is based on reads.** A direct-RNA read samples one molecule whatever the transcript's
  length, so TPM is `reads / total reads × 10⁶`, with no length correction. Gene TPM is the
  sum of its transcripts.
- **m6A call threshold.** By default, `modkit pileup` estimates the probability cutoff for
  calling a base modified separately for each sample. Set `pileup.filter_threshold` to use one
  cutoff for all samples of a project. See [limitations](#limitations).

## Differential m6A

Each entry in `contrasts` runs `modkit dmr pair` once, on the bedMethyl files of all samples in
the two conditions:

- Treated samples are passed as `-a`, control samples as `-b`, each sorted by `replicate`.
  modkit reports per-replicate results by pairing samples in that order, so treated
  replicate 1 is compared with control replicate 1.
- **Without `dmr.regions`**, every A site is tested on its own and gets a MAP-based p-value.
- **With `dmr.regions`**, the samples of each condition are pooled and every region gets a score
  and an effect size, but no p-value. The BED's first column must use the transcript names of
  the FASTA. Regions with no data in one condition are left out, and the log counts them.

`dmr/{contrast}.tsv` is modkit's output as written. `dmr/{contrast}.annotated.tsv` has the same
rows and columns, with these columns added on the right:

| Column | Description |
|---|---|
| `map_qvalue` | Benjamini–Hochberg q-value of `map_pvalue`, across all sites of the contrast. Single-site mode only |
| `balanced_map_qvalue` | The same for `balanced_map_pvalue`, present when a condition has replicates |
| `transcript_id`, `gene_id`, … | Transcript and gene annotation, from GENCODE names or `tx2gene` as for the TPM matrices |

### Reading the modkit columns

The column names are modkit's own. Because treated samples are `-a`:

| Column | Meaning here |
|---|---|
| `a_*` columns | Treated samples. `b_*` are the control samples. With replicates, `a_counts` and `a_total` are summed over them |
| `a_pct_modified`, `b_pct_modified` | Fraction of reads modified, 0 to 1, in treated and in control |
| `effect_size` | **Treated minus control**: `a_pct_modified − b_pct_modified`. Positive means more m6A in the treated condition, negative means less. It ranges from −1 to 1 |
| `map_pvalue` | MAP-based p-value that the difference is larger than 0.05, uncorrected. Single-site mode only |
| `balanced_map_pvalue`, `balanced_effect_size` | modkit's replicate-balanced versions of `map_pvalue` and `effect_size`, present when a condition has replicates. See the [modkit DMR documentation](https://nanoporetech.github.io/modkit/dmr_scoring_details.html) |
| `replicate_map_pvalues`, `replicate_effect_sizes` | One value per replicate pair, comma-separated. Only present when both conditions have the same number of samples |
| `score` | Size of the difference, larger is more different. It has no sign |
| `cohen_h` | Cohen's h, with the same sign as `effect_size` |
| `cohen_h_low`, `cohen_h_high` | 95% confidence interval of the *absolute* Cohen's h, so a large `cohen_h_low` means a confident change in either direction |

modkit notes that its MAP-based p-value is less reliable at high read depth, which is common on
highly expressed transcripts. It caps coverage for the p-value at the 95th percentile of each
condition (the cap is in the log). Ranking sites by `cohen_h_low`, together with `map_qvalue`,
is more robust than ranking by p-value alone.

## Limitations

- **One sample per condition:** with no replicates, DMR p-values mostly reflect read depth,
  not biological variation. Treat such comparisons as exploratory.
- **Per-sample thresholds:** different m6A call thresholds per sample can create or hide
  differences between conditions. This is the default unless `pileup.filter_threshold` is set.
  Choosing that value is left to the user for now.
- **No QC report yet:** mapping rates and read numbers have to be checked in the logs and
  Oarfish metadata.

## Roadmap

- [x] Project layout with validated configs and sample sheets
- [x] Pinned conda environments
- [x] Isoform-aware quantification with Oarfish, plus TPM and count matrices
- [x] Shared m6A threshold per project, and DMR as a workflow rule
- [ ] QC summary and recorded tool versions
- [ ] Small test dataset for checking changes
- [ ] Validation on real data against earlier results

## Repository layout

```text
workflow/
├── Snakefile          entry point
├── rules/             align, quant, modkit, dmr and shared setup
├── envs/              pinned conda environments
├── schemas/           config and sample sheet schemas
└── scripts/           quantification aggregation, DMR annotation
config/                templates for new projects
projects/              one folder per analysis
tools/                 helpers run by hand, not by the workflow, such as merging BAMs per barcode
docs/logo/             logo files
```

## Citing

If you use this workflow, please cite the tools it runs, as described on each project's page:
[Dorado](https://github.com/nanoporetech/dorado),
[modkit](https://github.com/nanoporetech/modkit),
[minimap2](https://github.com/lh3/minimap2),
[samtools and htslib](https://www.htslib.org),
[Oarfish](https://github.com/COMBINE-lab/oarfish) and
[Snakemake](https://snakemake.github.io).

## License

MIT, see [LICENSE](LICENSE). Questions and bug reports are welcome as
[GitHub issues](https://github.com/liscruk/np_m6a/issues).
