#!/bin/bash
# Map the remaining tissues, ONE AT A TIME, by calling process_tissue.sh for each.
#
# For every run, process_tissue.sh already does:
#   download .sra -> FASTQ -> Cell Ranger -> delete FASTQs, BAM and .sra
# so only one run's raw data is on disk at any moment.
#
# Finished runs are skipped, so it is safe to start this again after a stop.
#
# usage (runs in the background, keeps going after you log out):
#   nohup bash scripts/process_all_tissues.sh > logs/process_all_tissues.log 2>&1 &
#
# check progress:
#   tail -f logs/process_all_tissues.log


# ---------- settings ----------

project_folder=/data2/bfernando/ATAC_Seq

# tissues to map, in this order (seed series first, then the ATAC-only tissues)
# Root, Nodule and Hypocotyl are already mapped
tissues_to_map="GS_seeds HS_seeds CS_seeds EMS_seeds MMS_seeds Leaf Pod"


# ---------- run ----------

cd "$project_folder"

for tissue in $tissues_to_map; do

    echo ""
    echo "########## Starting $tissue  ($(date)) ##########"

    # map both assays (tissues with no snRNA just do scATAC)
    bash scripts/process_tissue.sh "$tissue" both > "logs/process_${tissue}.log" 2>&1 < /dev/null

    # stop everything if this tissue failed (e.g. download error, disk full)
    if [ $? -ne 0 ]; then
        echo "!!!!! $tissue FAILED, stopping. See logs/process_${tissue}.log"
        exit 1
    fi

    echo "########## Finished $tissue  ($(date)) ##########"
done

echo ""
echo "All tissues done ($(date))."
