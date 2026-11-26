#!/usr/bin/env bash
#
# Merge the uBAMs of each barcode into one BAM, keeping the modification calls.
#
# Not part of the workflow: run it once per sequencing run, then list the merged
# BAMs in samples.tsv. See "Merging BAMs per barcode" in the README.
#
# Dorado stores modification calls per read, in the MM/ML (and MN) tags, and
# samtools copies every read with all of its tags, so merging cannot change the
# calls. What can go wrong happens around the merge, and this script checks it:
#   - truncated input BAMs (samtools quickcheck)
#   - files basecalled with different modification models (@RG DS:modbase_models)
#   - reads lost during the merge, or present twice (read count and read ID check)
#   - input without modification calls (no MM tags)
#
# Files with identical headers are concatenated with `samtools cat`, which copies
# compressed blocks and is fast. Otherwise `samtools merge -c -p` combines the
# headers and keeps read groups with the same ID as one, instead of renaming them.
#
# Written for bash 3.2 (macOS) and newer.

set -euo pipefail

usage() {
    cat <<'EOF'
Usage: merge_barcode_ubams.sh [options] INPUT_DIR OUTPUT_DIR

Merge the *.bam files in every INPUT_DIR/barcode<number>/ folder into
OUTPUT_DIR/barcode<number>.bam, and write OUTPUT_DIR/merge_summary.tsv.
Other folders, such as unclassified/, are ignored.

Options:
  -t N   threads for samtools (default: 4)
  -f     overwrite merged BAMs that already exist (default: skip them)
  -M     allow files with different modification models within a barcode
         (default: stop, because modkit would pool calls from different models)
  -h     show this help

Example:
  tools/merge_barcode_ubams.sh -t 8 /data/run01/bam_pass /data/run01/merged
EOF
}

log()   { printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$*" >&2; }
warn()  { log "WARNING: $*"; }
error() { log "ERROR: $*"; }
die()   { error "$*"; exit 1; }

threads=4
force=0
allow_mixed=0

while getopts ":t:fMh" opt; do
    case $opt in
        t) threads=$OPTARG ;;
        f) force=1 ;;
        M) allow_mixed=1 ;;
        h) usage; exit 0 ;;
        :) die "option -$OPTARG needs a value" ;;
        \?) die "unknown option -$OPTARG (see -h)" ;;
    esac
done
shift $((OPTIND - 1))

if [[ $# -ne 2 ]]; then
    usage >&2
    exit 2
fi

case $threads in
    '' | *[!0-9]* | 0) die "-t needs a whole number of threads, got '$threads'" ;;
esac

in_dir=${1%/}
out_dir=${2%/}

command -v samtools > /dev/null || die "samtools not found in PATH"
# quickcheck -u accepts unaligned BAMs, which have no @SQ lines.
{ samtools quickcheck 2>&1 || true; } | grep -q -- '-u' \
    || die "$(samtools --version | head -n1) is too old: quickcheck has no -u option"
[[ -d $in_dir ]] || die "input folder not found: $in_dir"

# Find the barcode folders before creating anything, so a wrong INPUT_DIR
# leaves no empty output folder behind.
barcode_dirs=()
n_barcodes=0
ignored=""
for dir in "$in_dir"/*/; do
    [[ -d $dir ]] || continue
    name=$(basename "$dir")
    if [[ $name =~ ^barcode[0-9]+$ ]]; then
        barcode_dirs+=("${dir%/}")
        n_barcodes=$((n_barcodes + 1))
    else
        ignored="$ignored $name"
    fi
done
[[ $n_barcodes -gt 0 ]] \
    || die "no barcode<number> folders in $in_dir. Point it at the folder that holds them, such as bam_pass/."

mkdir -p "$out_dir"
out_dir=$(cd "$out_dir" && pwd -P)
# Scratch space next to the outputs, so the final mv is a rename on one filesystem.
work=$(mktemp -d "$out_dir/.merge_ubams.XXXXXX")
trap 'rm -rf "$work"' EXIT
trap 'exit 130' INT TERM
rows="$work/rows.tsv"
: > "$rows"

# Append one line to the summary table.
row() {
    local IFS=$'\t'
    printf '%s\n' "$*" >> "$rows"
}

# Values of KEY=... in a header's @RG DS fields, joined by commas, or "none".
rg_values() {
    local values
    values=$(grep '^@RG' "$2" | grep -o "$1=[^[:space:]]*" | cut -d= -f2- \
        | LC_ALL=C sort -u | paste -s -d, - || true)
    printf '%s\n' "${values:-none}"
}

# Distinct values of one column of a tab-separated file, joined by commas.
distinct() {
    cut -f"$1" "$2" | LC_ALL=C sort -u | paste -s -d, -
}

merge_barcode() {
    local name=$1 dir=$2
    local out="$out_dir/$name.bam"
    local tmp="$work/$name.bam"
    local fofn="$work/$name.fofn"
    local meta="$work/$name.meta"

    if [[ -e $out && $force -eq 0 ]]; then
        log "$name: $out exists, skipping it (-f overwrites)"
        row "$name" exists "$out" NA NA NA NA NA NA
        return 0
    fi

    find "$dir/" -mindepth 1 -maxdepth 1 -name '*.bam' \( -type f -o -type l \) \
        | LC_ALL=C sort > "$fofn"
    local n_files
    n_files=$(wc -l < "$fofn" | tr -d ' ')
    if [[ $n_files -eq 0 ]]; then
        warn "$name: no .bam files in $dir"
        row "$name" no_bams NA 0 NA NA NA NA NA
        return 0
    fi
    log "$name: $n_files BAM file(s)"

    # 1. Every input is complete: a valid header and an intact end-of-file block.
    if ! tr '\n' '\0' < "$fofn" | xargs -0 samtools quickcheck -u -v > "$work/$name.bad"; then
        error "$name: these BAMs are truncated or unreadable:"
        sed 's/^/    /' "$work/$name.bad" >&2
        return 1
    fi

    # 2. Per file: read count, models from the @RG line, and a header checksum.
    local f n expected=0 header_sum first_sum="" same_header=1
    : > "$meta"
    while IFS= read -r f; do
        # --no-PG: otherwise samtools adds its own @PG line, naming the file, and
        # no two headers would ever match.
        samtools view -H --no-PG "$f" > "$work/header.sam"
        header_sum=$(cksum < "$work/header.sam")
        if [[ -z $first_sum ]]; then
            first_sum=$header_sum
        elif [[ $header_sum != "$first_sum" ]]; then
            same_header=0
        fi
        n=$(samtools view -c -@ "$threads" "$f")
        expected=$((expected + n))
        printf '%s\t%s\t%s\n' \
            "$(rg_values basecall_model "$work/header.sam")" \
            "$(rg_values modbase_models "$work/header.sam")" \
            "$f" >> "$meta"
    done < "$fofn"

    if [[ $expected -eq 0 ]]; then
        error "$name: the input BAMs contain no reads"
        return 1
    fi

    # 3. One modification model per barcode. modkit estimates its call threshold
    #    from the probability distribution, which differs between models.
    local n_models n_unknown
    n_models=$(awk -F'\t' '$2 != "none"' "$meta" | cut -f2 | LC_ALL=C sort -u | wc -l | tr -d ' ')
    n_unknown=$(awk -F'\t' '$2 == "none"' "$meta" | wc -l | tr -d ' ')
    if [[ $n_models -gt 1 ]]; then
        if [[ $allow_mixed -eq 1 ]]; then
            warn "$name: files use $n_models modification models, merging anyway (-M)"
        else
            error "$name: files were basecalled with different modification models:"
            cut -f2 "$meta" | LC_ALL=C sort | uniq -c \
                | awk '{ printf "    %s file(s): %s\n", $1, $2 }' >&2
            error "    modkit would pool their calls. Split the files, or rerun with -M."
            return 1
        fi
    fi
    if [[ $n_unknown -gt 0 ]]; then
        warn "$name: $n_unknown file(s) name no modification model in @RG, so their model is not checked"
    fi

    # 4. Merge into scratch space.
    local method
    if [[ $same_header -eq 1 ]]; then
        method=cat
        samtools cat -b "$fofn" -o "$tmp"
    else
        method=merge
        samtools merge -c -p -@ "$threads" -b "$fofn" "$tmp"
    fi

    # 5. Check the result in one pass: read count, MM tags and read IDs.
    local reads mm
    : > "$work/$name.ids"
    samtools view -@ "$threads" "$tmp" \
        | awk -F'\t' -v ids="$work/$name.ids" '
            { print $1 > ids; if (index($0, "\tMM:Z:")) mm++ }
            END { print NR, mm + 0 }' \
        > "$work/$name.counts"
    read -r reads mm < "$work/$name.counts"

    if [[ $reads -ne $expected ]]; then
        error "$name: the merged BAM has $reads reads, the inputs have $expected"
        return 1
    fi

    # Dorado does not split direct-RNA reads, so a repeated read ID means the same
    # reads are in two files, for example after basecalling a run twice.
    local n_dups dup
    LC_ALL=C sort -T "$work" "$work/$name.ids" | uniq -d > "$work/$name.dups"
    n_dups=$(wc -l < "$work/$name.dups" | tr -d ' ')
    if [[ $n_dups -gt 0 ]]; then
        dup=$(head -n1 "$work/$name.dups")
        error "$name: $n_dups read IDs occur more than once, so those reads would be counted twice."
        error "    The first one, $dup, is in:"
        while IFS= read -r f; do
            if samtools view "$f" | awk -F'\t' -v id="$dup" '$1 == id { hit = 1 } END { exit !hit }'; then
                printf '    %s\n' "$f" >&2
            fi
        done < "$fofn"
        return 1
    fi

    if [[ $mm -eq 0 ]]; then
        error "$name: no read has an MM tag. Were these BAMs basecalled with --modified-bases?"
        return 1
    fi
    if [[ $mm -lt $reads ]]; then
        warn "$name: $((reads - mm)) of $reads reads have no MM tag"
    fi

    mv -f "$tmp" "$out"
    log "$name: $reads reads, $mm with modification calls, written with samtools $method"
    row "$name" merged "$out" "$n_files" "$reads" "$mm" "$method" \
        "$(distinct 1 "$meta")" "$(distinct 2 "$meta")"
}

log "$(samtools --version | head -n1), $threads threads, $n_barcodes barcode folders"
[[ -z $ignored ]] || log "ignoring folders:$ignored"
failed=""

for dir in "${barcode_dirs[@]}"; do
    name=$(basename "$dir")

    # A subshell with its own set -e: an unexpected samtools error stops this
    # barcode only. (set -e is ignored inside functions called from if, && or ||.)
    set +e
    (
        set -e
        merge_barcode "$name" "$dir"
    )
    status=$?
    set -e

    if [[ $status -ne 0 ]]; then
        failed="$failed $name"
        row "$name" failed NA NA NA NA NA NA NA
    fi
    rm -f "$work/$name".*
done

summary="$out_dir/merge_summary.tsv"
{
    printf 'barcode\tstatus\tbam\tinput_files\treads\treads_with_mm\tmethod\tbasecall_model\tmodbase_models\n'
    cat "$rows"
} > "$summary"
log "summary: $summary"

if [[ -n $failed ]]; then
    die "failed:$failed. Nothing was written for these barcodes."
fi
log "done"
