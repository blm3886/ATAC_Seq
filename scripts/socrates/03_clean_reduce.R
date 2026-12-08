# 03_clean_reduce.R
#
# Socrates step 2: from nuclei to a cleaned, normalised, reduced dataset.
#   1. remove nuclei with too many organelle reads (> 20%)
#   2. build the count matrix: 500-bp genome windows x nuclei
#   3. clean the matrix (drop rare / extremely common windows, nuclei with few open windows)
#   4. TF-IDF normalisation
#   5. SVD + UMAP
#   6. remove doublets
#
# Settings follow Zhang et al. 2025 (Cell); cleanData uses Socrates tutorial defaults.
#
# usage:  Rscript 03_clean_reduce.R <Tissue> <rep>
#   e.g.  /data1/bfernando/conda_envs/socrates/bin/Rscript 03_clean_reduce.R Root rep2

library(Socrates)
library(Matrix)


# ---------- inputs ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]
rep    <- inputs[2]
name   <- paste0(tissue, "_", rep)

work_folder <- file.path("/data2/bfernando/ATAC_Seq/scATAC", tissue, rep, "socrates")
setwd(work_folder)

# full path (not "../"): the socrates folder can be a link to /data1, where "../" leads elsewhere
cellranger_table <- file.path("/data2/bfernando/ATAC_Seq/scATAC", tissue, rep,
                              paste0(name, "_cellranger"), "outs", "singlecell.csv")
matrix_file      <- paste0(name, ".socrates_matrix.rds")


# ---------- 1 + 2. organelle filter and count matrix ----------
# (building the matrix takes ~30 min, so it is saved and re-used if the script is run again)

if (file.exists(matrix_file)) {

  soc <- readRDS(matrix_file)

} else {

  obj <- readRDS(paste0(name, ".socrates_qc.rds"))
  print(paste("Nuclei from step 02:", nrow(obj$meta.v3)))

  # Cell Ranger left the organelle reads out of the fragments file,
  # so take each barcode's organelle read count from Cell Ranger's singlecell.csv
  cellranger <- read.csv(cellranger_table)
  cellranger$organelle_fraction <- cellranger$mitochondrial / cellranger$total
  low_organelle_barcodes <- cellranger$barcode[cellranger$organelle_fraction <= 0.20]

  obj$meta.v3 <- obj$meta.v3[obj$meta.v3$cellID %in% low_organelle_barcodes, ]
  print(paste("Nuclei after organelle filter (<= 20%):", nrow(obj$meta.v3)))

  # count matrix: how many Tn5 cuts each nucleus has in each 500-bp window
  obj <- generateMatrix(obj, filtered = TRUE, windows = 500, peaks = FALSE)
  soc <- convertSparseData(obj)
  rm(obj)
  gc()
  saveRDS(soc, matrix_file)
}

# keep only the parts we need (saves a lot of memory)
soc <- list(counts = soc$counts, meta = soc$meta)
gc()
print(paste("Matrix:", nrow(soc$counts), "windows x", ncol(soc$counts), "nuclei"))


# ---------- 3. clean the matrix ----------
# min.c = nuclei need at least 1,000 open windows
# min.t = windows must be open in at least 0.1% of nuclei
# max.t = drop the 0.5% most-open windows (usually artefacts)

soc <- cleanData(soc, min.c = 1000, min.t = 0.001, max.t = 0.005, verbose = TRUE)
print(paste("After cleaning:", nrow(soc$counts), "windows x", ncol(soc$counts), "nuclei"))


# ---------- 4. TF-IDF normalisation ----------
# (Socrates' own tfidf() fails with the current DelayedArray package, so we compute it here)
#   TF  = each window's share of the nucleus' cuts, log-scaled
#   IDF = rare windows get more weight than windows open in every nucleus

counts <- soc$counts

term_frequency <- t(t(counts) / Matrix::colSums(counts))
term_frequency@x <- log1p(term_frequency@x * 10000)

inverse_document_frequency <- log(1 + ncol(counts) / Matrix::rowSums(counts))

soc$residuals <- Diagonal(x = inverse_document_frequency) %*% term_frequency
dimnames(soc$residuals) <- dimnames(counts)
soc$norm_method <- "tfidf"

rm(counts, term_frequency)
gc()


# ---------- 5. SVD + UMAP ----------
# num.var = NULL uses all cleaned windows (Socrates' default window selection is very slow here)

soc <- reduceDims(soc, method = "SVD", n.pcs = 25, cor.max = 0.4, num.var = NULL, verbose = TRUE)
soc <- projectUMAP(soc, metric = "correlation", k.near = 15)


# ---------- 6. remove doublets ----------
# threads = 2: every thread holds its own copy of the data
#   (4 threads used ~370 GB for a Nodule sample and filled the server's memory; 2 threads use about half)

soc <- detectDoublets(soc, threads = 2)
soc <- filterDoublets(soc, filterRatio = 1.0, removeDoublets = TRUE)
print(paste("Nuclei after doublet removal:", ncol(soc$counts)))


# ---------- 7. save ----------
# save only the parts needed later (the full object has pieces R cannot save)

parts_to_save <- c("counts", "meta", "residuals", "PCA", "UMAP", "norm_method", "rdMethod")
parts_to_save <- intersect(parts_to_save, names(soc))

saveRDS(soc[parts_to_save], paste0(name, ".socrates_clean.rds"))
write.table(soc$meta, paste0(name, ".clean_cells_meta.tsv"), sep = "\t", quote = FALSE)
print("Done.")
