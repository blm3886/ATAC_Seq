#!/bin/bash
# Process Root scATAC reps 2-5: .sra -> FASTQ -> rename + gzip -> cellranger-atac count -> delete FASTQs
# Same steps as rep1 (done by hand). One replicate at a time to limit disk use.
set -uo pipefail

SRA_BIN=/data1/bfernando/software/sratoolkit.3.4.1-ubuntu64/bin
PIGZ=/data1/bfernando/conda_envs/scatac/bin/pigz
CELLRANGER=/data1/bfernando/software/cellranger-atac-2.2.0/cellranger-atac
REF=/data2/bfernando/ATAC_Seq/reference/cellranger_atac/Wm82a6_phytozome
ATAC=/data2/bfernando/ATAC_Seq/scATAC/Root            # .sra files + Cell Ranger results live here
FQ=/data1/bfernando/ATAC_Seq_fastq/Root                 # FASTQs go on /data1 (temporary)

# replicate name and its SRA run
for pair in rep2:SRR29429332 rep3:SRR29429331 rep4:SRR29429330 rep5:SRR29429329; do
    rep=${pair%%:*}
    srr=${pair##*:}
    sample=Root_${rep}
    echo "=============== $sample ($srr) started $(date) ==============="

    # skip replicates that already finished
    if [ -f "$ATAC/$rep/${sample}_cellranger/outs/web_summary.html" ]; then
        echo "already done, skipping"; continue
    fi

    mkdir -p "$FQ/$rep"
    cd "$FQ/$rep"

    # 1. .sra -> 4 FASTQ files (skip if already converted)
    if [ ! -f "${srr}_4.fastq" ] && [ ! -f "${sample}_S1_L001_R3_001.fastq.gz" ]; then
        "$SRA_BIN/fasterq-dump" "$ATAC/$rep/$srr/$srr.sra" \
            --split-files --include-technical --threads 16 \
            --temp "$FQ/$rep" --outdir "$FQ/$rep" || { echo "fasterq-dump FAILED"; exit 1; }
    fi

    # 2. rename to 10x names (_1=I1 index, _2=R1 DNA, _3=R2 barcode, _4=R3 DNA)
    [ -f "${srr}_1.fastq" ] && mv "${srr}_1.fastq" "${sample}_S1_L001_I1_001.fastq"
    [ -f "${srr}_2.fastq" ] && mv "${srr}_2.fastq" "${sample}_S1_L001_R1_001.fastq"
    [ -f "${srr}_3.fastq" ] && mv "${srr}_3.fastq" "${sample}_S1_L001_R2_001.fastq"
    [ -f "${srr}_4.fastq" ] && mv "${srr}_4.fastq" "${sample}_S1_L001_R3_001.fastq"

    # 3. compress (only files not compressed yet)
    for f in "${sample}"_S1_L001_*_001.fastq; do
        [ -f "$f" ] && "$PIGZ" -p 16 "$f"
    done

    # 4. Cell Ranger ATAC (output folder goes in $ATAC/$rep)
    cd "$ATAC/$rep"
    "$CELLRANGER" count --id="${sample}_cellranger" --reference="$REF" \
        --fastqs="$FQ/$rep" --sample="$sample" \
        --localcores=32 --localmem=128 || { echo "cellranger FAILED for $sample"; exit 1; }

    # 5. if successful, delete the FASTQs (the .sra can regenerate them)
    if [ -f "$ATAC/$rep/${sample}_cellranger/outs/web_summary.html" ]; then
        rm -f "$FQ/$rep"/*.fastq.gz
        echo "$sample done, FASTQs removed $(date)"
    fi
done
echo "=============== ALL REPS FINISHED $(date) ==============="
