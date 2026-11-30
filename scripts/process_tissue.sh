#!/bin/bash
# Process every run of ONE tissue from samples.tsv, one run at a time:
#   download .sra -> FASTQ (gzipped) -> check read layout -> Cell Ranger -> clean up
#
# usage:  process_tissue.sh <Tissue> [scATAC|snRNA|both]
#   e.g.  process_tissue.sh Nodule both
#         process_tissue.sh Root snRNA
#
# Disk rules (/data2 is ~93% full):
#   - everything big (.sra, FASTQs, Cell Ranger runs) lives on /data1
#   - the /data2 project folder only gets a symlink to each result
#   - after a run succeeds: FASTQs, the ATAC BAM (~47 GB) and the .sra are deleted
#     (.sra re-downloads in ~10 min; set KEEP_SRA=1 to keep it)
# Safe to re-run: finished runs are skipped.
set -uo pipefail

TISSUE=${1:?usage: process_tissue.sh <Tissue> [scATAC|snRNA|both]}
ASSAY=${2:-both}

# ---------- settings ----------
BASE=/data2/bfernando/ATAC_Seq                # project folder (samples.tsv, symlinks)
WORK=/data1/bfernando/ATAC_Seq_work           # .sra + FASTQs (temporary)
RESULTS=/data1/bfernando/ATAC_Seq_results     # Cell Ranger outputs (kept)
CORES=32                                      # shared server: don't take all 64
MEM=200                                       # GB of RAM for Cell Ranger
MIN_FREE_GB=500                               # stop if /data1 has less than this free
KEEP_SRA=${KEEP_SRA:-0}

# ---------- tools ----------
AWS=/data1/bfernando/bin/aws
SRA_BIN=/data1/bfernando/software/sratoolkit.3.4.1-ubuntu64/bin
PIGZ=/data1/bfernando/conda_envs/scatac/bin/pigz
CR_ATAC=/data1/bfernando/software/cellranger-atac-2.2.0/cellranger-atac
CR_RNA=/data1/bfernando/software/cellranger/cellranger-10.1.0/cellranger
REF_ATAC=$BASE/reference/cellranger_atac/Wm82a6_phytozome
REF_RNA=$BASE/reference/cellranger_rna/Wm82a6_phytozome_rna
TO_FASTQGZ=$BASE/scripts/sra_to_fastqgz.sh    # used for snRNA (2 reads)

# small helpers
log()      { echo "$(date '+%F %T')  $*"; }
free_gb()  { df -BG --output=avail /data1 | tail -1 | tr -dc '0-9'; }
read_len() { zcat "$1" | head -2 | tail -1 | tr -d '\n' | wc -c; }   # length of the first read in a .fastq.gz

# ---------- one run ----------
process_run() {   # arguments: assay tissue rep SRR
    local assay=$1 tissue=$2 rep=$3 srr=$4
    local sample out sra fq
    if [ "$assay" = scATAC ]; then sample=${tissue}_${rep}; else sample=${tissue}_snRNA_${rep}; fi
    out=$RESULTS/$assay/$tissue/$rep/${sample}_cellranger     # Cell Ranger output folder
    sra=$WORK/sra/$srr.sra
    fq=$WORK/fastq/$assay/$tissue/$rep

    log "===== $sample ($srr) ====="

    # 0. skip if already finished
    if [ -f "$out/outs/web_summary.html" ]; then log "already done, skipping"; return 0; fi
    # (older runs, e.g. Root, have their results directly in the project folder)
    if [ -f "$BASE/$assay/$tissue/$rep/$(basename "$out")/outs/web_summary.html" ]; then
        log "already done (in project folder), skipping"; return 0
    fi

    # disk check before starting anything big
    if [ "$(free_gb)" -lt "$MIN_FREE_GB" ]; then
        log "STOP: only $(free_gb) GB free on /data1"; exit 1
    fi

    # 1. download the .sra from NCBI's public AWS bucket (skip if already here)
    mkdir -p "$WORK/sra"
    local old=$BASE/$assay/$tissue/$rep/$srr/$srr.sra   # where download_sra.sh put the root files
    if [ ! -f "$sra" ] && [ -f "$old" ]; then
        log "using existing $old"; sra=$old; KEEP_SRA=1
    fi
    if [ ! -f "$sra" ]; then
        log "downloading $srr"
        "$AWS" s3 cp --no-sign-request --only-show-errors \
            "s3://sra-pub-run-odp/sra/$srr/$srr" "$sra.part" || { log "download FAILED"; exit 1; }
        mv "$sra.part" "$sra"
    fi

    # 2. .sra -> gzipped FASTQs with 10x names
    mkdir -p "$fq"
    if [ "$assay" = scATAC ]; then
        # ATAC has 4 reads: _1=I1 index(8), _2=R1 DNA, _3=R2 barcode(16), _4=R3 DNA
        if [ ! -f "$fq/${sample}_S1_L001_R3_001.fastq.gz" ]; then
            log "fasterq-dump"
            "$SRA_BIN/fasterq-dump" "$sra" --split-files --include-technical \
                --threads 16 --temp "$fq" --outdir "$fq" || { log "fasterq-dump FAILED"; exit 1; }
            mv "$fq/${srr}_1.fastq" "$fq/${sample}_S1_L001_I1_001.fastq"
            mv "$fq/${srr}_2.fastq" "$fq/${sample}_S1_L001_R1_001.fastq"
            mv "$fq/${srr}_3.fastq" "$fq/${sample}_S1_L001_R2_001.fastq"
            mv "$fq/${srr}_4.fastq" "$fq/${sample}_S1_L001_R3_001.fastq"
            "$PIGZ" -p 16 "$fq"/*.fastq
        fi
        # sanity check: the barcode read (R2) must be 16 bp, or the read order is not what we think
        local bc; bc=$(read_len "$fq/${sample}_S1_L001_R2_001.fastq.gz")
        [ "$bc" -eq 16 ] || { log "STOP: R2 should be the 16 bp barcode but is ${bc} bp"; exit 1; }
    else
        # snRNA has 2 reads: _1=R1 (barcode+UMI in the first 28 bp; stored at full length, e.g. 151 bp
        # -- Cell Ranger only uses the first 28 bp), _2=R2 cDNA.
        # No length check here: confirm the read order via "Valid Barcodes" (~95%) in web_summary.html.
        if [ ! -f "$fq/${sample}_S1_L001_R2_001.fastq.gz" ]; then
            log "sra_to_fastqgz"
            bash "$TO_FASTQGZ" "$sra" "$fq" "$sample" || { log "FASTQ conversion FAILED"; exit 1; }
        fi
    fi

    # 3. Cell Ranger (run from the parent folder so --id lands in $out)
    mkdir -p "$(dirname "$out")"
    cd "$(dirname "$out")"
    rm -rf "$out"     # a failed earlier attempt leaves a locked half-finished folder
    if [ "$assay" = scATAC ]; then
        "$CR_ATAC" count --id="$(basename "$out")" --reference="$REF_ATAC" \
            --fastqs="$fq" --sample="$sample" \
            --localcores=$CORES --localmem=$MEM || { log "cellranger-atac FAILED"; exit 1; }
    else
        "$CR_RNA" count --id="$(basename "$out")" --transcriptome="$REF_RNA" \
            --fastqs="$fq" --sample="$sample" --create-bam=false \
            --localcores=$CORES --localmem=$MEM || { log "cellranger FAILED"; exit 1; }
    fi

    # 4. clean up only if Cell Ranger really finished
    if [ -f "$out/outs/web_summary.html" ]; then
        rm -rf "$fq"                                     # FASTQs
        rm -f "$out/outs/possorted_bam.bam" "$out/outs/possorted_bam.bam.bai"   # ATAC BAM (not needed: we use fragments)
        [ "$KEEP_SRA" = 1 ] || rm -f "$sra"
        # symlink the result into the project folder on /data2
        mkdir -p "$BASE/$assay/$tissue/$rep"
        ln -sfn "$out" "$BASE/$assay/$tissue/$rep/$(basename "$out")"
        log "$sample DONE ($(free_gb) GB free on /data1)"
    fi
}

# ---------- main: loop over this tissue's runs in samples.tsv ----------
# samples.tsv columns: 1=assay 2=tissue 3=rep 6=SRR
log "##### $TISSUE ($ASSAY) started #####"
awk -F'\t' -v t="$TISSUE" -v a="$ASSAY" \
    'NR>1 && $2==t && (a=="both" || $1==a) {print $1, $2, $3, $6}' "$BASE/samples.tsv" > "$WORK/runs_$$.txt"
[ -s "$WORK/runs_$$.txt" ] || { log "no runs found for '$TISSUE' / '$ASSAY' (check spelling vs samples.tsv)"; exit 1; }
cat "$WORK/runs_$$.txt"

while read -r assay tissue rep srr; do
    # </dev/null: stop Cell Ranger/aws from eating the rest of the run list from stdin
    process_run "$assay" "$tissue" "$rep" "$srr" < /dev/null
done < "$WORK/runs_$$.txt"
rm -f "$WORK/runs_$$.txt"
log "##### $TISSUE ($ASSAY) finished #####"
