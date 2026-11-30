#!/bin/bash
# 01_make_tn5_bed.sh
#
# Turn Cell Ranger's fragments file into a Tn5 cut-site file for Socrates.
# Each fragment has two ends, and each end is one place where Tn5 cut the DNA:
#
#   fragment:   Chr01  793  1321  BARCODE-1  1
#   cut sites:  Chr01  793  794   BARCODE-1  +     (left end)
#               Chr01  1320 1321  BARCODE-1  -     (right end)
#
# usage:  bash 01_make_tn5_bed.sh <Tissue> <rep>
#   e.g.  bash 01_make_tn5_bed.sh Root rep2

TISSUE=$1
REP=$2

FRAGMENTS=/data2/bfernando/ATAC_Seq/scATAC/$TISSUE/$REP/${TISSUE}_${REP}_cellranger/outs/fragments.tsv.gz
OUTDIR=/data2/bfernando/ATAC_Seq/scATAC/$TISSUE/$REP/socrates
OUTFILE=$OUTDIR/${TISSUE}_${REP}.tn5.bed.gz

mkdir -p "$OUTDIR"

if [ -f "$OUTFILE" ]; then
    echo "already exists: $OUTFILE"
    exit 0
fi

echo "making $OUTFILE"

# skip the header lines (they start with #), print the two cut sites of every fragment,
# then sort by chromosome and position
zcat "$FRAGMENTS" \
  | grep -v '^#' \
  | awk 'BEGIN {OFS = "\t"}
         {
           chrom = $1; start = $2; end = $3; barcode = $4
           print chrom, start,   start + 1, barcode, "+"
           print chrom, end - 1, end,       barcode, "-"
         }' \
  | sort -k1,1 -k2,2n -S 20G --parallel=8 -T "$OUTDIR" \
  | gzip > "$OUTFILE"

echo "done"
