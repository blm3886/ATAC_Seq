#!/bin/bash
# Download all GSE270392 (Zhang et al. 2025 Cell, soybean atlas) scATAC + snRNA runs as .sra files.
#   scATAC -> /data2/bfernando/ATAC_Seq/scATAC/<tissue>/<rep>/SRRxxx/SRRxxx.sra
#   snRNA  -> /data2/bfernando/ATAC_Seq/snRNA/...  (symlink to /data1/bfernando/ATAC_Seq_snRNA)
# Source: NCBI's public SRA copy on AWS (s3://sra-pub-run-odp), ~90 MB/s vs ~2-3 MB/s with prefetch.
# Order: Root first (scATAC, then snRNA), then every other tissue.
# Keep the .sra files: they hold all 4 reads incl. the 16 bp cell barcode (ENA FASTQs drop it).
# Safe to re-run: a run is skipped when the local size equals the S3 size; partial files are redone.
# Stops queueing new runs if the target disk drops below MIN_FREE_GB.
set -uo pipefail

BASE=/data2/bfernando/ATAC_Seq
JOBS=${JOBS:-2}
MIN_FREE_GB=${MIN_FREE_GB:-400}
LOG=$BASE/logs/download_sra.log

free_gb() { df -BG --output=avail "$1" | tail -1 | tr -dc '0-9'; }

fetch() {  # $1=SRR $2=folder
  local srr=$1 dir=$BASE/$2/$1
  local s3=s3://sra-pub-run-odp/sra/$srr/$srr out=$BASE/$2/$1/$1.sra
  local want; want=$(aws s3 ls --no-sign-request "$s3" | awk '{print $3}')
  [ -n "$want" ] || { echo "$(date '+%F %T') FAIL  $srr: not found at $s3"; return 1; }
  if [ -f "$out" ] && [ "$(stat -c %s "$out")" = "$want" ]; then
    echo "$(date '+%F %T') skip  $srr ($2) already downloaded"; return 0
  fi
  mkdir -p "$dir"; rm -f "$dir"/*.tmp "$dir"/*.prf "$dir"/*.lock "$dir"/*.part
  local f; f=$(free_gb "$(readlink -f "$dir")")
  if [ "$f" -lt "$MIN_FREE_GB" ]; then
    echo "$(date '+%F %T') STOP  $srr ($2): only ${f}G free (< ${MIN_FREE_GB}G)"; return 1
  fi
  echo "$(date '+%F %T') start $srr -> $2 ($((want/1000000000)) GB, ${f}G free)"
  if aws s3 cp --no-sign-request --only-show-errors "$s3" "$out.part" && [ "$(stat -c %s "$out.part")" = "$want" ]; then
    mv "$out.part" "$out"
    echo "$(date '+%F %T') done  $srr ($((want/1000000000)) GB)"
  else
    echo "$(date '+%F %T') FAIL  $srr ($2): download error or size mismatch"; return 1
  fi
}
export -f fetch free_gb; export BASE MIN_FREE_GB

{
  awk -F'\t' 'NR>1 && $1=="scATAC" && $2=="Root"' "$BASE/samples.tsv"
  awk -F'\t' 'NR>1 && $1=="snRNA"  && $2=="Root"' "$BASE/samples.tsv"
  awk -F'\t' 'NR>1 && $2!="Root"' "$BASE/samples.tsv"
} | awk -F'\t' '{print $6, $9}' \
  | xargs -P "$JOBS" -L1 bash -c 'fetch "$0" "$1"' 2>&1 | tee -a "$LOG"

echo "$(date '+%F %T') === finished pass: $(find "$BASE/scATAC" "$BASE/snRNA/" -name '*.sra' | wc -l)/43 .sra files present ===" | tee -a "$LOG"
