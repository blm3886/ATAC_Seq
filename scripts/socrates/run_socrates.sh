#!/bin/bash
# run_socrates.sh
#
# Run the whole Socrates pipeline for one replicate:
#   01 fragments -> Tn5 cut sites
#   02 call nuclei
#   03 organelle filter, count matrix, clean, normalise, UMAP, doublets
#   04 cluster + UMAP plots
#
# usage:  bash run_socrates.sh <Tissue> <rep>
#   e.g.  bash run_socrates.sh Root rep2
#
# Output: /data2/bfernando/ATAC_Seq/scATAC/<Tissue>/<rep>/socrates/
# Log:    /data2/bfernando/ATAC_Seq/logs/socrates_<Tissue>_<rep>.log

TISSUE=$1
REP=$2

SCRIPTS=/data2/bfernando/ATAC_Seq/scripts/socrates
RSCRIPT=/data1/bfernando/conda_envs/socrates/bin/Rscript
export PATH=/data1/bfernando/conda_envs/socrates/bin:$PATH     # so Socrates finds macs2

echo "===== $TISSUE $REP started $(date) ====="

bash     $SCRIPTS/01_make_tn5_bed.sh $TISSUE $REP || { echo "step 01 FAILED"; exit 1; }
$RSCRIPT $SCRIPTS/02_call_cells.R    $TISSUE $REP || { echo "step 02 FAILED"; exit 1; }
$RSCRIPT $SCRIPTS/03_clean_reduce.R  $TISSUE $REP || { echo "step 03 FAILED"; exit 1; }
$RSCRIPT $SCRIPTS/04_cluster.R       $TISSUE $REP || { echo "step 04 FAILED"; exit 1; }

echo "===== $TISSUE $REP finished $(date) ====="
