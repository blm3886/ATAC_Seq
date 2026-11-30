# Root rep1, Socrates part 2: organelle filter, count matrix, clean, normalize, UMAP, doublets
# Settings follow Zhang et al. 2025 (Cell) Methods; cleanData uses Socrates tutorial defaults
library(Socrates)
library(Matrix)

matrix_file <- "Root_rep1.socrates_matrix.rds"

if (file.exists(matrix_file)) {
    # matrix already built in an earlier run -> just load it (skips the ~30 min build)
    soc <- readRDS(matrix_file)
} else {
    obj <- readRDS("Root_rep1.socrates_qc.rds")
    cat("cells after findCells:", nrow(obj$meta.v3), "\n")

    # ---- 1. organelle filter (paper: <= 20% organelle) ----
    # Cell Ranger left ChrC/ChrM out of the fragments file, so take organelle counts from singlecell.csv
    sc <- read.csv("../Root_rep1_cellranger/outs/singlecell.csv")
    sc$organelle_frac <- sc$mitochondrial / sc$total
    keep <- sc$barcode[sc$organelle_frac <= 0.20]
    obj$meta.v3 <- obj$meta.v3[obj$meta.v3$cellID %in% keep, ]
    cat("cells after organelle filter:", nrow(obj$meta.v3), "\n")

    # ---- 2. count matrix: cells x 500-bp genome windows (paper: window size 500) ----
    obj <- generateMatrix(obj, filtered = TRUE, windows = 500, peaks = FALSE)
    soc <- convertSparseData(obj)
    rm(obj); gc()
    saveRDS(soc, matrix_file)
}

# keep only what the next steps need (drops the 232M-row cut-site table etc. -> much less memory)
soc <- list(counts = soc$counts, meta = soc$meta)
gc()
cat("matrix (windows x cells):", dim(soc$counts), "\n")

# ---- 3. clean the matrix (Socrates tutorial defaults) ----
# remove windows cut in too few cells (min.t), the top 0.5% most-cut windows (max.t),
# and cells with too few open windows (min.c)
soc <- cleanData(soc, min.c = 1000, min.t = 0.001, max.t = 0.005, verbose = TRUE)
cat("after cleanData (windows x cells):", dim(soc$counts), "\n")

# ---- 4. TF-IDF normalization ----
# Socrates' tfidf() breaks with current DelayedArray, so compute the same thing directly, keeping it sparse.
counts <- soc$counts
tf  <- t(t(counts) / Matrix::colSums(counts))                    # fraction of each cell's cuts per window
tf@x <- log1p(tf@x * 10000)                                      # log scaling (Socrates default)
idf <- log(1 + ncol(counts) / Matrix::rowSums(counts))           # rare windows get more weight
soc$residuals   <- Diagonal(x = idf) %*% tf                      # = tf * idf, but stays sparse
dimnames(soc$residuals) <- dimnames(counts)
soc$norm_method <- "tfidf"
rm(counts, tf); gc()

# ---- 5. reduce dimensions + UMAP (paper's settings) ----
# num.var = NULL: use all cleaned windows (skips Socrates' very slow loess step on millions of windows)
soc <- reduceDims(soc, method = "SVD", n.pcs = 25, cor.max = 0.4, num.var = NULL, verbose = TRUE)
soc <- projectUMAP(soc, metric = "correlation", k.near = 15)

# ---- 6. doublets (paper: filterRatio = 1.0, removeDoublets = TRUE) ----
# threads = 4: with 16, some parallel workers failed silently
soc <- detectDoublets(soc, threads = 4)
soc <- filterDoublets(soc, filterRatio = 1.0, removeDoublets = TRUE)
cat("cells after doublet removal:", ncol(soc$counts), "\n")

# ---- 7. save ----
# save only the parts needed downstream (the full object has nested leftovers R can't serialize)
keep_slots <- intersect(c("counts", "meta", "residuals", "PCA", "UMAP", "norm_method", "rdMethod"), names(soc))
saveRDS(soc[keep_slots], "Root_rep1.socrates_clean.rds")
write.table(soc$meta, "Root_rep1.clean_cells_meta.tsv", sep = "\t", quote = FALSE)
cat("saved slots:", keep_slots, "\n")
