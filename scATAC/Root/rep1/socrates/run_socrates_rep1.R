# Socrates on Root rep1, following Zhang et al. 2025 (Cell) scATAC methods
library(Socrates)
socrates_imports <- parent.env(asNamespace("Socrates"))
unlockBinding("makeTxDbFromGFF", socrates_imports)
assign("makeTxDbFromGFF", txdbmaker::makeTxDbFromGFF, envir = socrates_imports)


# ---- inputs ----
bed   <- "Root_rep1.tn5.bed.gz"                     # Tn5 cut sites (nuclear chromosomes)
ann   <- "Wm82a6_phytozome.Chr.gene.gff3"           # gene models, for TSS positions
sizes <- "/data2/bfernando/ATAC_Seq/reference/Gmax_Wm82a6.withOrganelles.chrom.sizes"

# 1. load cut sites + annotation + chromosome sizes
obj <- loadBEDandGenomeData(bed, ann, sizes)

# 2. call ACRs (peaks) with MACS2 on all cut sites pooled -- paper's settings
obj <- callACRs(obj, genomesize = 8.0e8, shift = -75, extsize = 150, fdr = 0.1,
                output = "Root_rep1_bulk_peaks", tempdir = "./macs2_temp")

# 3. per-barcode metrics: total Tn5 insertions, fraction near TSS (1 kb window), fraction in ACRs
obj <- buildMetaData(obj, tss.window = 1000)

# 4. cell calling -- paper: >= 1,000 Tn5 insertions, >= 20% near TSS, >= 20% in ACRs
obj <- findCells(obj,
                 min.tn5 = 1000,
                 filt.tss = TRUE,  tss.min.freq  = 0.2,
                 filt.frip = TRUE, frip.min.freq = 0.2,
                 doplot = TRUE, prefix = "Root_rep1")

# 5. how many cells passed?
cat("cells passing Socrates filters:", nrow(obj$meta), "\n")

# 6. save
saveRDS(obj, "Root_rep1.socrates_qc.rds")
write.table(obj$meta, "Root_rep1.cells_meta.tsv", sep = "\t", quote = FALSE)
