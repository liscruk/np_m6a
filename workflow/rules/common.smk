import csv
import re
from pathlib import Path

from snakemake.exceptions import WorkflowError
from snakemake.logging import logger
from snakemake.utils import validate

REPO_ROOT = Path(workflow.basedir).parent
SCHEMA_DIR = Path(workflow.basedir) / "schemas"
SAMPLE_COLUMNS = ["sample", "bam", "condition", "replicate", "basecall_model"]
SAMPLE_SCHEMA = str(SCHEMA_DIR / "samples.schema.yaml")

if not config:
    raise WorkflowError(
        "No project config given. Run: "
        "snakemake --configfile projects/<name>/config.yaml --use-conda --cores <n>"
    )

validate(config, schema=str(SCHEMA_DIR / "config.schema.yaml"))


def resolve_repo_path(path):
    """Resolve a config path relative to the repository root."""
    path = Path(path)
    return path if path.is_absolute() else REPO_ROOT / path


def read_sample_sheet(path):
    """Read and validate a tab-separated sample sheet. Lines starting with # are ignored."""
    if not path.is_file():
        raise WorkflowError(f"Sample sheet not found: {path}")

    # utf-8-sig drops the byte-order mark that Excel puts before the first column name.
    with open(path, newline="", encoding="utf-8-sig") as handle:
        lines = (line for line in handle if line.strip() and not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t")
        if reader.fieldnames != SAMPLE_COLUMNS:
            raise WorkflowError(
                f"{path}: expected columns {SAMPLE_COLUMNS}, found {reader.fieldnames}"
            )

        rows = []
        for line_number, row in enumerate(reader, start=1):
            if None in row or None in row.values():
                raise WorkflowError(f"{path}: data row {line_number} has the wrong number of columns")
            try:
                row["replicate"] = int(row["replicate"])
            except ValueError:
                raise WorkflowError(
                    f"{path}: data row {line_number} has a non-integer replicate: {row['replicate']!r}"
                )
            try:
                validate(row, schema=SAMPLE_SCHEMA)
            except WorkflowError as error:
                # validate() calls every failure a config file error; name the sheet and row.
                raise WorkflowError(
                    f"{path}: data row {line_number} ({row['sample']!r}) is invalid", error
                )
            rows.append(row)

    if not rows:
        raise WorkflowError(f"{path}: no samples defined")
    return rows


def find_duplicates(values):
    seen, duplicates = set(), set()
    for value in values:
        (duplicates if value in seen else seen).add(value)
    return sorted(duplicates, key=str)


def check_design(rows, contrasts, sheet):
    """Reject sample sheets and contrasts that would silently produce wrong comparisons."""
    # Names are compared ignoring case: on macOS volumes, which are case-insensitive,
    # KO_1 and ko_1 would write to the same output files.
    checks = {
        "sample names (ignoring case)": [row["sample"].casefold() for row in rows],
        "BAM paths": [row["bam"] for row in rows],
        "condition/replicate pairs": [(row["condition"], row["replicate"]) for row in rows],
    }
    for label, values in checks.items():
        duplicates = find_duplicates(values)
        if duplicates:
            raise WorkflowError(f"{sheet}: duplicate {label}: {duplicates}")

    duplicates = find_duplicates(contrast["name"].casefold() for contrast in contrasts)
    if duplicates:
        raise WorkflowError(f"Duplicate contrast names (ignoring case): {duplicates}")

    conditions = {row["condition"] for row in rows}
    for contrast in contrasts:
        name, control, treated = contrast["name"], contrast["control"], contrast["treated"]
        if control == treated:
            raise WorkflowError(f"Contrast {name}: control and treated are both {control!r}")
        missing = sorted({control, treated} - conditions)
        if missing:
            raise WorkflowError(
                f"Contrast {name}: conditions {missing} are not in {sheet}. "
                f"Available: {sorted(conditions)}"
            )


SAMPLE_SHEET = resolve_repo_path(config["samples"])
SAMPLE_ROWS = read_sample_sheet(SAMPLE_SHEET)
CONTRASTS = config.get("contrasts", [])
check_design(SAMPLE_ROWS, CONTRASTS, SAMPLE_SHEET)

SAMPLES = [row["sample"] for row in SAMPLE_ROWS]
SAMPLE_BAMS = {row["sample"]: row["bam"] for row in SAMPLE_ROWS}
RESULTS = str(Path(config["results"]))
REF_TX = config["reference"]["transcriptome"]
TX2GENE = (
    str(resolve_repo_path(config["reference"]["tx2gene"]))
    if "tx2gene" in config["reference"]
    else None
)

PILEUP_THRESHOLD = config.get("pileup", {}).get("filter_threshold")
PILEUP_THRESHOLD_ARGS = (
    f"--filter-threshold {PILEUP_THRESHOLD}" if PILEUP_THRESHOLD is not None else ""
)

DMR_CONFIG = config.get("dmr", {})
DMR_MIN_COVERAGE = DMR_CONFIG.get("min_valid_coverage", 10)
DMR_REGIONS = str(resolve_repo_path(DMR_CONFIG["regions"])) if "regions" in DMR_CONFIG else None


def samples_in(condition):
    """Samples of one condition, sorted by replicate.

    modkit pairs replicates by their order on the command line (first treated with
    first control), so the order has to be stable and meaningful.
    """
    rows = sorted(
        (row for row in SAMPLE_ROWS if row["condition"] == condition),
        key=lambda row: row["replicate"],
    )
    return [row["sample"] for row in rows]


def warn_about_design(contrast_samples, threshold):
    """Warn about designs that run but give weak or biased DMR results."""
    for name, groups in contrast_samples.items():
        n_treated, n_control = len(groups["treated"]), len(groups["control"])
        if min(n_treated, n_control) == 1:
            logger.warning(
                f"Contrast {name}: a condition has only one sample, so DMR p-values "
                "reflect read depth rather than biological variation. Treat it as exploratory."
            )
        if n_treated != n_control:
            logger.warning(
                f"Contrast {name}: {n_treated} treated and {n_control} control samples. "
                "modkit reports per-replicate columns only for equal group sizes."
            )
    if contrast_samples and threshold is None:
        logger.warning(
            "pileup.filter_threshold is not set, so modkit estimates an m6A call threshold "
            "per sample. This can create or hide differences between conditions."
        )


CONTRAST_SAMPLES = {
    contrast["name"]: {
        "treated": samples_in(contrast["treated"]),
        "control": samples_in(contrast["control"]),
    }
    for contrast in CONTRASTS
}
warn_about_design(CONTRAST_SAMPLES, PILEUP_THRESHOLD)


wildcard_constraints:
    sample="|".join(re.escape(sample) for sample in SAMPLES),
    contrast="|".join(re.escape(name) for name in CONTRAST_SAMPLES),


def get_input_bam(wildcards):
    return SAMPLE_BAMS[wildcards.sample]
