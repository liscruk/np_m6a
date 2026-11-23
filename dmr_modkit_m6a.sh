#!/usr/bin/env bash

t="/Volumes/Work_Hot2/METL3_KO/analysis/bedMethyl/METL3_H10_mod.sorted.bed.gz"
h="/Volumes/Work_Hot2/METL3_KO/analysis/bedMethyl/METL3_KO_mod.sorted.bed.gz"

ref="/Users/chris/Documents/src/hg38/transcriptome/gencode.v47.transcripts.fasta"

dmr_result="/Volumes/Work_Hot2/METL3_KO/analysis/dmr_pair/mettl3_ko.csv"

#roi="/Volumes/Work_Hot2/Collab_Elias/data/ref/panelv3/Panel_v3_RL10kb.bed"
# roi="/Users/chris/Documents/src/hg38/CpG/hg38_CpG_masked.bed"


RUST_BACKTRACE=FULL modkit dmr pair \
  -a "${h}" \
  -b "${t}" \
  --header \
  -o "mettl3ko.csv" \
  --ref "${ref}" \
  --force \
  --base A \
  --threads "6" \
  --log-filepath "dmr.mettl3.log"