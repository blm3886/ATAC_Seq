# 02_call_cells.R
#
# Socrates step 1: find which barcodes are real nuclei.
#   - load Tn5 cut sites + gene annotation
#   - call ACRs (open-chromatin peaks) on all cut sites pooled together
#   - for every barcode: count cut sites, fraction near genes' TSS, fraction inside ACRs
#   - keep barcodes that pass the paper's thresholds
#
# Settings follow Zhang et al. 2025 (Cell): >= 1,000 Tn5 cuts, >= 20% near TSS, >= 20% in ACRs.
#
# usage:  Rscript 02_call_cells.R <Tissue> <rep>
#   e.g.  /data1/bfernando/conda_envs/socrates/bin/Rscript 02_call_cells.R Root rep2

library(Socrates)

# Socrates uses an old function name; point it to the new package that has it (txdbmaker)
socrates_imports <- parent.env(asNamespace("Socrates"))
unlockBinding("makeTxDbFromGFF", socrates_imports)
assign("makeTxDbFromGFF", txdbmaker::makeTxDbFromGFF, envir = socrates_imports)


# ---------- inputs ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]
rep    <- inputs[2]
name   <- paste0(tissue, "_", rep)          # e.g. Root_rep2

work_folder <- file.path("/data2/bfernando/ATAC_Seq/scATAC", tissue, rep, "socrates")
setwd(work_folder)

tn5_bed     <- paste0(name, ".tn5.bed.gz")
annotation  <- "/data2/bfernando/ATAC_Seq/reference/Wm82a6_phytozome.Chr.gene.gff3"
chrom_sizes <- "/data2/bfernando/ATAC_Seq/reference/Gmax_Wm82a6.withOrganelles.chrom.sizes"

print(paste("Socrates cell calling for", name))


# ---------- 1. load cut sites, genes and chromosome sizes ----------

obj <- loadBEDandGenomeData(tn5_bed, annotation, chrom_sizes)


# ---------- 2. call ACRs (peaks) on all cut sites together ----------

obj <- callACRs(obj,
                genomesize = 8.0e8,
                shift      = -75,
                extsize    = 150,
                fdr        = 0.1,
                output     = paste0(name, "_bulk_peaks"),
                tempdir    = "./macs2_temp")


# ---------- 3. per-barcode numbers: cut sites, % near TSS, % in ACRs ----------

obj <- buildMetaData(obj, tss.window = 1000)


# ---------- 4. keep barcodes that look like real nuclei ----------

obj <- findCells(obj,
                 min.tn5       = 1000,
                 filt.tss      = TRUE,
                 tss.min.freq  = 0.2,
                 filt.frip     = TRUE,
                 frip.min.freq = 0.2,
                 doplot        = TRUE,
                 prefix        = name)

print(paste("Nuclei passing Socrates filters:", nrow(obj$meta.v3)))


# ---------- 5. save ----------

saveRDS(obj, paste0(name, ".socrates_qc.rds"))
write.table(obj$meta.v3, paste0(name, ".cells_meta.tsv"), sep = "\t", quote = FALSE)
print("Done.")
