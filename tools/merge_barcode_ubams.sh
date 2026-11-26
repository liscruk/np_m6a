#!/usr/bin/env bash
#
# merge_barcode_ubams.sh: merge the uBAMs of each barcode into one BAM, keeping the
# modification calls.
#
# Not part of the workflow: run it by hand once per sequencing run, then list the
# merged BAMs in samples.tsv. See "Merging BAMs per barcode" in the README.
#
# Why merging is safe
#   Dorado stores modification calls per read, in the MM/ML (and MN) tags, and
#   samtools copies every read with all of its tags, so merging cannot change the
#   calls. What can go wrong happens around the merge, and this script checks it:
#     - truncated input BAMs (samtools quickcheck)
#     - files basecalled with different modification models (@RG DS:modbase_models)
#     - reads lost during the merge, or present twice (read count and read ID check)
#     - input without modification calls (no MM tags)
#
# How files are joined
#   Files with identical headers are concatenated with `samtools cat`, which copies
#   compressed blocks and is fast. Otherwise `samtools merge -c -p` combines the
#   headers and keeps read groups with the same ID as one, instead of renaming them.
#
# Outputs, in OUTPUT_DIR
#   barcode<N>.bam     One per barcode that passed every check. It is built in a
#                      scratch folder and moved into place only at the end, so an
#                      existing file is always complete.
#   merge_summary.tsv  One row per barcode folder, rewritten on every run. Columns:
#                      barcode, status (merged, exists, no_bams or failed), bam,
#                      input_files, reads, reads_with_mm, method (cat or merge),
#                      basecall_model, modbase_models. Barcodes skipped because
#                      their BAM already exists have NA counts.
#
# Exit status
#   0    every barcode was merged, skipped as existing, or had no BAMs
#   1    at least one barcode failed a check, or setup failed
#   2    wrong command line
#   130  interrupted (Ctrl-C or SIGTERM); the scratch folder is removed
#
# Written for bash 3.2 (macOS) and newer: no associative arrays, mapfile or ${var,,}.

# -e: stop at the first failing command.
# -u: an unset variable is an error instead of an empty string.
# pipefail: a pipeline fails when any stage fails, not only the last one, so
#   `samtools view broken.bam | awk ...` cannot pass just because awk succeeded.
set -euo pipefail

# --- Messages ----------------------------------------------------------------

usage() {
    # The quoted 'EOF' prints the text exactly as written, without expanding $.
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

Exit status: 0 when all barcodes are fine, 1 when one failed, 2 for wrong usage.

Example:
  tools/merge_barcode_ubams.sh -t 8 /data/run01/bam_pass /data/run01/merged
EOF
}

# All messages go to stderr, so stdout never carries anything but data.
log()   { printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$*" >&2; }
warn()  { log "WARNING: $*"; }
error() { log "ERROR: $*"; }
die()   { error "$*"; exit 1; }

# --- Command line ------------------------------------------------------------

threads=4
force=0
allow_mixed=0

# getopts is a shell builtin and behaves the same on macOS and Linux, unlike the
# external getopt. "t:" takes a value. The leading ":" makes getopts report errors
# through the ":" (missing value) and "?" (unknown option) cases instead of
# printing its own messages.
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
# Drop the parsed options, so $1 and $2 are the two folders.
shift $((OPTIND - 1))

if [[ $# -ne 2 ]]; then
    usage >&2
    exit 2
fi

# A positive whole number: reject an empty value, any non-digit, and 0.
case $threads in
    '' | *[!0-9]* | 0) die "-t needs a whole number of threads, got '$threads'" ;;
esac

# Strip one trailing slash, so paths read in/barcode01 rather than in//barcode01.
in_dir=${1%/}
out_dir=${2%/}

# --- Preflight checks --------------------------------------------------------

command -v samtools > /dev/null || die "samtools not found in PATH"

# Test for the feature this script needs rather than a version number:
# quickcheck -u accepts unaligned BAMs, which have no @SQ lines. Without
# arguments, quickcheck prints its usage and exits 1; "|| true" stops that exit
# status from failing the pipeline. The pattern matches -u only where the usage
# lists an option: at the start of a line, followed by whitespace.
{ samtools quickcheck 2>&1 || true; } | grep -Eq '^[[:space:]]*-u[[:space:]]' \
    || die "$(samtools --version | head -n1) is too old: quickcheck has no -u option"

[[ -d $in_dir ]] || die "input folder not found: $in_dir"

# --- Find the barcode folders ------------------------------------------------

# This happens before anything is created, so a wrong INPUT_DIR leaves no empty
# output folder behind.
barcode_dirs=()
n_barcodes=0
ignored=""
# The trailing "/" makes the glob match directories only, symlinks to directories
# included, and bash returns the matches sorted. A glob that matches nothing stays
# as literal text, which the -d test skips.
for dir in "$in_dir"/*/; do
    [[ -d $dir ]] || continue
    name=$(basename "$dir")
    # The regex must stay unquoted: a quoted right-hand side of =~ is compared as
    # a plain string. ^...$ rejects names such as barcode_old or barcode01_bak.
    if [[ $name =~ ^barcode[0-9]+$ ]]; then
        barcode_dirs+=("${dir%/}")
        n_barcodes=$((n_barcodes + 1))
    else
        ignored="$ignored $name"
    fi
done
# Besides the message, this check guards the main loop: before bash 4.4,
# expanding an empty array as "${barcode_dirs[@]}" is an error under set -u.
[[ $n_barcodes -gt 0 ]] \
    || die "no barcode<number> folders in $in_dir. Point it at the folder that holds them, such as bam_pass/."

# --- Output and scratch folders ----------------------------------------------

mkdir -p "$out_dir"
# Absolute, with symlinks resolved, so the summary's bam column can go into
# samples.tsv as it is. The cd runs in a subshell and does not move this script.
out_dir=$(cd "$out_dir" && pwd -P)

# Scratch space inside OUTPUT_DIR: on the same filesystem as the outputs, so the
# final mv of each BAM is an instant, atomic rename rather than a copy.
work=$(mktemp -d "$out_dir/.merge_ubams.XXXXXX")
# Remove the scratch folder however the script ends: normally, through die, or
# through a set -e abort. Subshells reset traps, so this does not fire when the
# subshell of one barcode ends (see the main loop).
trap 'rm -rf "$work"' EXIT
# Turn Ctrl-C and SIGTERM (as sent by SLURM at the time limit) into a normal exit,
# which runs the EXIT trap. 130 = 128 + SIGINT. Only SIGKILL cannot be caught: it
# leaves a hidden .merge_ubams.* folder behind, but never a partial barcode<N>.bam.
trap 'exit 130' INT TERM

# Summary rows are collected in a file, because merge_barcode runs in a subshell
# and cannot set variables in this shell.
rows="$work/rows.tsv"
: > "$rows"

# --- Helpers -----------------------------------------------------------------

# Append one tab-separated line to the summary table: row FIELD...
# "$*" joins the arguments with the first character of IFS. The local IFS makes
# that a tab, and the change ends with the function.
row() {
    local IFS=$'\t'
    printf '%s\n' "$*" >> "$rows"
}

# Values of KEY=... in the @RG DS fields of a header file, joined by commas, or
# "none": rg_values KEY HEADER_FILE
# Dorado writes them as space-separated pairs, for example
#   DS:runid=... basecall_model=... modbase_models=...
# so a value ends at the next space or tab. cut -f2- keeps everything after the
# first "=". "|| true" covers the whole pipeline: under pipefail, a header without
# @RG lines makes grep exit 1. BSD paste (macOS) needs the final "-" for stdin.
rg_values() {
    local values
    values=$(grep '^@RG' "$2" | grep -o "$1=[^[:space:]]*" | cut -d= -f2- \
        | LC_ALL=C sort -u | paste -s -d, - || true)
    printf '%s\n' "${values:-none}"
}

# Distinct values of one column of a tab-separated file, joined by commas:
# distinct COLUMN FILE
distinct() {
    cut -f"$1" "$2" | LC_ALL=C sort -u | paste -s -d, -
}

# --- Merge one barcode -------------------------------------------------------

# merge_barcode NAME DIR
# Checks and merges the BAMs in DIR into OUTPUT_DIR/NAME.bam, and writes the
# summary row. Returns 0 when the barcode was merged, skipped or empty, and 1 when
# a check failed; for a failure the main loop writes the row. The main loop runs
# it in a subshell with set -e, so an unexpected samtools error also ends it with
# a non-zero status.
# Scratch files, all named NAME.*: .fofn (input list), .meta (models per file),
# .bad (failed quickcheck), .bam (merge result), .counts, .ids and .dups.
merge_barcode() {
    local name=$1 dir=$2
    local out="$out_dir/$name.bam"
    local tmp="$work/$name.bam"
    local fofn="$work/$name.fofn"
    local meta="$work/$name.meta"

    # A merged BAM only appears once every check has passed (see the mv at the
    # end), so one that exists is complete and can be skipped.
    if [[ -e $out && $force -eq 0 ]]; then
        log "$name: $out exists, skipping it (-f overwrites)"
        row "$name" exists "$out" NA NA NA NA NA NA
        return 0
    fi

    # List the inputs as a "file of file names", which samtools reads with -b.
    # "$dir/": with the trailing slash, find also enters a barcode folder that is
    # a symlink. -mindepth/-maxdepth 1: direct children only, no recursion.
    # -type l: symlinked BAMs count too; a broken link fails quickcheck below.
    # LC_ALL=C sort: byte order, so the merge order is the same on every machine.
    find "$dir/" -mindepth 1 -maxdepth 1 -name '*.bam' \( -type f -o -type l \) \
        | LC_ALL=C sort > "$fofn"
    local n_files
    # Reading through < keeps the file name out of wc's output, and tr removes
    # the spaces that macOS wc puts before the number.
    n_files=$(wc -l < "$fofn" | tr -d ' ')
    if [[ $n_files -eq 0 ]]; then
        warn "$name: no .bam files in $dir"
        row "$name" no_bams NA 0 NA NA NA NA NA
        return 0
    fi
    log "$name: $n_files BAM file(s)"

    # 1. Every input is complete: a valid header and an intact end-of-file block.
    #    NUL-separated names survive spaces, and xargs splits a long list (MinKNOW
    #    writes thousands of files) into several calls under the OS argument
    #    limit. xargs fails when any call fails. -u: unaligned input. -v: failing
    #    files go to stdout (.bad); samtools' explanations stay on stderr.
    if ! tr '\n' '\0' < "$fofn" | xargs -0 samtools quickcheck -u -v > "$work/$name.bad"; then
        error "$name: these BAMs are truncated or unreadable:"
        sed 's/^/    /' "$work/$name.bad" >&2
        return 1
    fi

    # 2. Per file: a header checksum, the read count, and the models from @RG.
    local f n expected=0 header_sum first_sum="" same_header=1
    : > "$meta"
    # IFS= and -r read each line exactly, keeping spaces and backslashes.
    while IFS= read -r f; do
        # --no-PG: otherwise samtools adds its own @PG line, naming the file, and
        # no two headers would ever match.
        samtools view -H --no-PG "$f" > "$work/header.sam"
        # cksum is POSIX; md5sum (Linux) and md5 (macOS) are not both available.
        header_sum=$(cksum < "$work/header.sam")
        if [[ -z $first_sum ]]; then
            first_sum=$header_sum
        elif [[ $header_sum != "$first_sum" ]]; then
            same_header=0
        fi
        # This decompresses every input once more on top of the merge, but gives
        # a total that the merged BAM must match (checked after the merge).
        n=$(samtools view -c -@ "$threads" "$f")
        expected=$((expected + n))
        # .meta columns: basecall_model, modbase_models, path.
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
    #    Models are compared per file as a whole: a file with two models (say m6A
    #    and pseU) has one value such as "a,b". Files without the key are "none"
    #    and are only warned about; check 5 still catches input without MM tags.
    local n_models n_unknown
    n_models=$(awk -F'\t' '$2 != "none"' "$meta" | cut -f2 | LC_ALL=C sort -u | wc -l | tr -d ' ')
    n_unknown=$(awk -F'\t' '$2 == "none"' "$meta" | wc -l | tr -d ' ')
    if [[ $n_models -gt 1 ]]; then
        if [[ $allow_mixed -eq 1 ]]; then
            warn "$name: files use $n_models modification models, merging anyway (-M)"
        else
            error "$name: files were basecalled with different modification models:"
            # How many files use each model, so the odd ones out are easy to find.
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
    #    cat copies the compressed blocks without decoding them, but takes the
    #    header of the first file only, so it is used only when all headers are
    #    identical and nothing can be lost.
    #    merge decodes and re-encodes. -c keeps @RG lines with the same ID as one;
    #    without it samtools renames them and rewrites the RG tag of every read.
    #    -p does the same for @PG. The output is given by position, not -o, which
    #    older samtools versions also accept. Read order does not matter in an
    #    unaligned BAM: reMap sorts the reads after aligning them.
    local method
    if [[ $same_header -eq 1 ]]; then
        method=cat
        samtools cat -b "$fofn" -o "$tmp"
    else
        method=merge
        samtools merge -c -p -@ "$threads" -b "$fofn" "$tmp"
    fi

    # 5. Check the result in one pass: read count, MM tags and read IDs.
    #    In awk, "> ids" opens the file once and keeps appending, unlike ">" in
    #    the shell. index() finds the literal text, which is faster than a regex;
    #    the leading tab anchors it to the start of a tag field. NR is the number
    #    of reads, and "mm + 0" prints 0 rather than "" when no read had a tag.
    #    The counts go through a file and read, not "< <(...)": set -e cannot see
    #    a failure inside a process substitution.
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
    # sort -T keeps sort's temporary files in the scratch folder rather than /tmp,
    # which is often small on cluster nodes. uniq -d prints each repeated ID once.
    local n_dups dup
    LC_ALL=C sort -T "$work" "$work/$name.ids" | uniq -d > "$work/$name.dups"
    n_dups=$(wc -l < "$work/$name.dups" | tr -d ' ')
    if [[ $n_dups -gt 0 ]]; then
        dup=$(head -n1 "$work/$name.dups")
        error "$name: $n_dups read IDs occur more than once, so those reads would be counted twice."
        error "    The first one, $dup, is in:"
        # Name the files that contain the first repeated ID. awk reads to the end
        # instead of exiting at the first hit: an early exit would kill samtools
        # with SIGPIPE, and under pipefail the test would then fail on a match.
        while IFS= read -r f; do
            if samtools view "$f" | awk -F'\t' -v id="$dup" '$1 == id { hit = 1 } END { exit !hit }'; then
                printf '    %s\n' "$f" >&2
            fi
        done < "$fofn"
        return 1
    fi

    # Without any MM tag there is nothing for modkit to count. Some reads without
    # one usually mean that files basecalled without --modified-bases were mixed in.
    if [[ $mm -eq 0 ]]; then
        error "$name: no read has an MM tag. Were these BAMs basecalled with --modified-bases?"
        return 1
    fi
    if [[ $mm -lt $reads ]]; then
        warn "$name: $((reads - mm)) of $reads reads have no MM tag"
    fi

    # All checks passed: rename into place. The only line that writes NAME.bam.
    mv -f "$tmp" "$out"
    log "$name: $reads reads, $mm with modification calls, written with samtools $method"
    row "$name" merged "$out" "$n_files" "$reads" "$mm" "$method" \
        "$(distinct 1 "$meta")" "$(distinct 2 "$meta")"
}

# --- Main loop ---------------------------------------------------------------

log "$(samtools --version | head -n1), $threads threads, $n_barcodes barcode folders"
[[ -z $ignored ]] || log "ignoring folders:$ignored"
failed=""

for dir in "${barcode_dirs[@]}"; do
    name=$(basename "$dir")

    # Bash switches set -e off for the whole body of a function called from if,
    # &&, || or !, and it cannot be switched back on inside. So
    # "merge_barcode ... || failed=..." would carry on past a failed samtools.
    # Instead, the function runs in a subshell started as a plain command, where
    # its own set -e works. An unexpected error then stops this barcode only, and
    # set +e keeps that from stopping the whole script.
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
    # Remove this barcode's scratch files, including the BAM of a failed merge,
    # so disk use does not grow from one barcode to the next.
    rm -f "$work/$name".*
done

# --- Summary and exit status -------------------------------------------------

# Written once, after all barcodes, so it always lists every folder of this run.
summary="$out_dir/merge_summary.tsv"
{
    printf 'barcode\tstatus\tbam\tinput_files\treads\treads_with_mm\tmethod\tbasecall_model\tmodbase_models\n'
    cat "$rows"
} > "$summary"
log "summary: $summary"

# Exit 1 when any barcode failed, so a calling script or cluster job notices.
if [[ -n $failed ]]; then
    die "failed:$failed. Nothing was written for these barcodes."
fi
log "done"
