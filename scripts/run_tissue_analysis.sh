#!/bin/bash
# run_tissue_analysis.sh
#
# Run the whole analysis for ONE already-mapped tissue, step by step:
#   1. Socrates on every scATAC replicate (one at a time: ~370 GB memory each)
#   2. merge the scATAC replicates (Harmony)
#   3. snRNA clusters + marker genes          (skipped if the tissue has no snRNA)
#   4. gene accessibility                      (skipped if no snRNA)
#   5. ATAC vs RNA correlation                 (skipped if no snRNA)
#   6. accessibility model comparison          (skipped if no snRNA)
#
# usage (runs in the background):
#   nohup bash scripts/run_tissue_analysis.sh Nodule > logs/analysis_Nodule.log 2>&1 &
#
# Run ONE tissue at a time (two tissues together can fill the server's memory).
#
# Each step writes its own log in logs/. If a step fails, the script stops there.


# ---------- settings ----------

tissue=$1
project_folder=/data2/bfernando/ATAC_Seq
socrates_R=/data1/bfernando/conda_envs/socrates/bin/Rscript
seurat_R=/data1/bfernando/conda_envs/scintegrate/bin/Rscript

# limit the threads of the maths libraries (otherwise each R grabs every core on the server)
export OPENBLAS_NUM_THREADS=4
export OMP_NUM_THREADS=4

cd "$project_folder"


# ---------- which replicates does this tissue have? (from samples.tsv) ----------

atac_reps=$(awk -F'\t' -v t="$tissue" '$1=="scATAC" && $2==t {print $3}' samples.tsv)
rna_reps=$(awk -F'\t' -v t="$tissue" '$1=="snRNA" && $2==t {print $3}' samples.tsv)
echo "$(date)  $tissue | scATAC: $atac_reps | snRNA: ${rna_reps:-none}"


# ---------- 1. Socrates on each scATAC replicate, ONE AT A TIME ----------
# (not side by side: the doublet step needs ~370 GB of memory per sample)

for rep in $atac_reps; do
    echo "$(date)  starting Socrates $tissue $rep"
    bash scripts/socrates/run_socrates.sh "$tissue" "$rep" > "logs/socrates_${tissue}_${rep}.log" 2>&1
done

# check that every replicate produced its clean object
for rep in $atac_reps; do
    if [ ! -f "scATAC/$tissue/$rep/socrates/${tissue}_${rep}.socrates_clean.rds" ]; then
        echo "!!!!! Socrates failed for $rep, see logs/socrates_${tissue}_${rep}.log"
        exit 1
    fi
done
echo "$(date)  Socrates done for all replicates"


# ---------- 2. merge the scATAC replicates ----------

$socrates_R scripts/socrates/05_merge_reps.R "$tissue" > "logs/socrates_${tissue}_merged.log" 2>&1 \
    || { echo "!!!!! merge failed, see logs/socrates_${tissue}_merged.log"; exit 1; }
echo "$(date)  merge done"


# ---------- 3-6. snRNA and ATAC vs RNA (only if the tissue has snRNA) ----------

if [ -z "$rna_reps" ]; then
    echo "$(date)  $tissue has no snRNA: stopping after the ATAC merge. Done."
    exit 0
fi

$seurat_R snRNA_analysis/03_cluster_markers.R "$tissue" > "logs/snRNA_clusters_${tissue}.log" 2>&1 \
    || { echo "!!!!! snRNA clustering failed, see logs/snRNA_clusters_${tissue}.log"; exit 1; }
echo "$(date)  snRNA clusters done"

$seurat_R integration/01_gene_accessibility.R "$tissue"  > "logs/integration_${tissue}.log" 2>&1 \
    && $seurat_R integration/02_atac_rna_correlation.R "$tissue" >> "logs/integration_${tissue}.log" 2>&1 \
    || { echo "!!!!! ATAC vs RNA failed, see logs/integration_${tissue}.log"; exit 1; }
echo "$(date)  ATAC vs RNA correlation done"

$seurat_R integration/03_compare_accessibility_models.R "$tissue" > "logs/accessibility_models_${tissue}.log" 2>&1 \
    || { echo "!!!!! model comparison failed, see logs/accessibility_models_${tissue}.log"; exit 1; }
echo "$(date)  model comparison done"

echo "$(date)  ALL DONE for $tissue"
