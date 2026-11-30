#!/bin/bash
# Convert an .sra to compressed FASTQ without the big uncompressed peak:
# split the spots into chunks, run fastq-dump --gzip on each chunk in parallel, then join the .gz files.
# Stops everything if the output folder grows beyond LIMIT_GB.
# usage: sra_to_fastqgz.sh <file.sra> <outdir> <sample_name>
set -uo pipefail

SRA=$1; OUT=$2; SAMPLE=$3
JOBS=16
LIMIT_GB=${LIMIT_GB:-220}
BIN=/data1/bfernando/software/sratoolkit.3.4.1-ubuntu64/bin

size_gb() { du -s --block-size=1G "$OUT" | cut -f1; }

# ---- watcher: every 60 s, stop all fastq-dump jobs if the folder is over the limit ----
(
  while sleep 60; do
    s=$(size_gb)
    if [ "$s" -gt "$LIMIT_GB" ]; then
      echo "!!! $OUT is ${s} GB (> ${LIMIT_GB} GB): stopping fastq-dump jobs" >&2
      pkill -f "bin/fastq-dump $SRA"
      touch "$OUT/STOPPED_SIZE_LIMIT"
      exit 0
    fi
  done
) &
WATCHER=$!
trap 'kill $WATCHER 2>/dev/null' EXIT

# ---- 1. split the run into JOBS chunks and convert each, compressed ----
N=$("$BIN/vdb-dump" --info "$SRA" | awk -F: '/^SEQ/{gsub(/[ ,]/,"",$2); print $2}')
CHUNK=$(( (N + JOBS - 1) / JOBS ))
echo "spots: $N -> $JOBS chunks of $CHUNK  (size limit ${LIMIT_GB} GB)"

mkdir -p "$OUT/chunks"
for i in $(seq 0 $((JOBS - 1))); do
    start=$(( i * CHUNK + 1 )); end=$(( (i + 1) * CHUNK )); [ $end -gt $N ] && end=$N
    echo "$i $start $end"
done | xargs -P "$JOBS" -L1 bash -c '
    mkdir -p '"$OUT"'/chunks/c$0
    '"$BIN"'/fastq-dump '"$SRA"' -N $1 -X $2 --split-files --gzip -O '"$OUT"'/chunks/c$0 > /dev/null \
      && echo "chunk $0 done ($(date +%T))"'

if [ -f "$OUT/STOPPED_SIZE_LIMIT" ]; then
    echo "=== STOPPED: size limit reached. Chunks kept in $OUT/chunks for inspection. ==="; exit 1
fi
for i in $(seq 0 $((JOBS - 1))); do
    ls "$OUT/chunks/c$i/"*_2.fastq.gz >/dev/null 2>&1 || { echo "=== chunk $i missing/failed ==="; exit 1; }
done

# ---- 2. join chunks in order: R1 first (then delete its pieces), then R2 -> keeps the peak low ----
cat $(for i in $(seq 0 $((JOBS - 1))); do echo "$OUT/chunks/c$i/"*_1.fastq.gz; done) > "$OUT/${SAMPLE}_S1_L001_R1_001.fastq.gz"
rm -f "$OUT"/chunks/c*/*_1.fastq.gz
cat $(for i in $(seq 0 $((JOBS - 1))); do echo "$OUT/chunks/c$i/"*_2.fastq.gz; done) > "$OUT/${SAMPLE}_S1_L001_R2_001.fastq.gz"
rm -r "$OUT/chunks"

ls -lh "$OUT"
echo "=== DONE ($(size_gb) GB) ==="
