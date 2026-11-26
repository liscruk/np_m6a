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
> since the move to Oarfish. Differential m6A testing is still a separate script,
> see [Differential m6A](#differential-m6a). Planned work is listed in the [roadmap](#roadmap).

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

## Requirements

- [Snakemake](https://snakemake.github.io) 8.25 or newer, with conda. Every rule brings a
  pinned conda environment from `workflow/envs/`, created on the first run with `--use-conda`.
- **Input reads:** Dorado modBAMs with m6A calls in `MM`/`ML` tags.
- **Reference:** a transcriptome FASTA. GENCODE transcriptomes work as they are. For any other
  transcriptome, provide a [`tx2gene`](#configuration) table for gene-level results.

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

## Configuration

Each analysis is a folder under `projects/` with a `config.yaml` and a `samples.tsv`.
Templates are in [`config/`](config).

### `config.yaml`

| Key | Required | Description |
|---|---|---|
| `project` | yes | Short project name |
| `results` | yes | Output directory |
| `reference.transcriptome` | yes | Transcriptome FASTA for mapping, quantification and pileup |
| `reference.tx2gene` | no | Tab-separated `transcript`, `gene` and optional `gene_name`, no header. Needed for gene-level results when transcript names are not GENCODE-style |
| `reference.genome` | no | Matching genome FASTA, recorded for reference only |
| `samples` | yes | Path to the sample sheet, relative to the repository root |
| `contrasts` | no | Comparisons, each with `name`, `control` and `treated` conditions. Validated now, used by the planned DMR rule |
| `threads` | yes | Threads per multi-threaded job |

### `samples.tsv`

Tab-separated, one row per sample. Lines starting with `#` are ignored.

| Column | Description |
|---|---|
| `sample` | Unique name, used in output file names |
| `bam` | Path to the modBAM |
| `condition` | Experimental condition, referenced by `contrasts` |
| `replicate` | Replicate number, starting at 1 |
| `basecall_model` | `fast`, `hac` or `sup` |

### Validation

Before any job starts, the workflow checks the config and sample sheet against the schemas in
[`workflow/schemas/`](workflow/schemas) and stops with a clear message on:

- unknown or missing config keys
- missing or extra sample sheet columns, and rows of the wrong length
- duplicate sample names, duplicate BAM paths, or a condition and replicate used twice
- a contrast that names a condition missing from the sample sheet, or compares a condition with itself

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
└── logs/                                  Oarfish and aggregation logs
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
- **Modification tags survive alignment.** `samtools fastq -T MM,ML` writes the tags into the
  FASTQ header, and `minimap2 -y` copies them back into the alignments.
- **TPM is based on reads.** A direct-RNA read samples one molecule whatever the transcript's
  length, so TPM is `reads / total reads × 10⁶`, with no length correction. Gene TPM is the
  sum of its transcripts.
- **m6A call threshold.** `modkit pileup` estimates the probability cutoff for calling a base
  modified separately for each sample. See [limitations](#limitations).

## Differential m6A

[`dmr_modkit_m6a.sh`](dmr_modkit_m6a.sh) runs `modkit dmr pair` on two bedMethyl files from
this workflow. Its input, reference and output paths are written into the script, so edit
them before each use. It is planned to become a workflow rule driven by `contrasts`.

## Limitations

- **One sample per condition:** with no replicates, DMR p-values mostly reflect read depth,
  not biological variation. Treat such comparisons as exploratory.
- **Per-sample thresholds:** different m6A call thresholds per sample can create or hide
  differences between conditions. A shared threshold per project is planned.
- **No QC report yet:** mapping rates and read numbers have to be checked in the logs and
  Oarfish metadata.

## Roadmap

- [x] Project layout with validated configs and sample sheets
- [x] Pinned conda environments
- [x] Isoform-aware quantification with Oarfish, plus TPM and count matrices
- [ ] Shared m6A threshold per project, and DMR as a workflow rule
- [ ] QC summary and recorded tool versions
- [ ] Small test dataset for checking changes
- [ ] Validation on real data against earlier results

## Repository layout

```text
workflow/
├── Snakefile          entry point
├── rules/             align, quant, modkit and shared setup
├── envs/              pinned conda environments
├── schemas/           config and sample sheet schemas
└── scripts/           quantification aggregation
config/                templates for new projects
projects/              one folder per analysis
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
