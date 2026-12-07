# 05_merge_reps.R
#
# Merge all scATAC replicates of one tissue into ONE dataset and cluster them together.
# Input: each replicate's cleaned Socrates object from step 03 (<Tissue>_<rep>.socrates_clean.rds)
#
#   1. read every replicate (nuclei were already QC'd and doublet-filtered per replicate)
#   2. combine the count matrices (500-bp windows x nuclei) into one big matrix
#   3. clean the merged matrix (drop windows that are almost never / always open)
#   4. TF-IDF normalisation
#   5. SVD (like PCA)
#   6. Harmony: remove differences between replicates (batch effect)
#   7. UMAP + Louvain clustering
#   8. plots and tables
#
# usage:  Rscript 05_merge_reps.R <Tissue> [resolution]
#   e.g.  /data1/bfernando/conda_envs/socrates/bin/Rscript 05_merge_reps.R Root
#
# Output: /data2/bfernando/ATAC_Seq/scATAC/<Tissue>/merged/

library(Socrates)
library(Matrix)
library(harmony)
library(ggplot2)


# ---------- settings ----------

inputs     <- commandArgs(trailingOnly = TRUE)
tissue     <- inputs[1]
resolution <- ifelse(length(inputs) >= 2, as.numeric(inputs[2]), 0.4)   # higher = more clusters

project_folder <- "/data2/bfernando/ATAC_Seq"
tissue_folder  <- file.path(project_folder, "scATAC", tissue)
output_folder  <- file.path(tissue_folder, "merged")
dir.create(output_folder, showWarnings = FALSE)

number_of_components <- 25    # SVD components (same as per-replicate step 03)


# ---------- 1. read every replicate ----------
# the list of replicates comes from samples.tsv

samples  <- read.delim(file.path(project_folder, "samples.tsv"))
rep_list <- samples$rep[samples$assay == "scATAC" & samples$tissue == tissue]
print(paste("Replicates:", paste(rep_list, collapse = ", ")))

counts_per_rep <- list()
meta_per_rep   <- list()

for (rep in rep_list) {

  rep_file <- file.path(tissue_folder, rep, "socrates", paste0(tissue, "_", rep, ".socrates_clean.rds"))
  rep_data <- readRDS(rep_file)

  # every replicate uses barcodes like "AAAC...-1", so add the replicate name to keep them unique
  new_names <- paste0(rep, "_", colnames(rep_data$counts))

  counts <- rep_data$counts
  colnames(counts) <- new_names

  meta <- rep_data$meta[colnames(rep_data$counts), ]
  meta$original_barcode <- meta$cellID
  meta$cellID <- new_names
  meta$rep    <- rep
  rownames(meta) <- new_names

  counts_per_rep[[rep]] <- counts
  meta_per_rep[[rep]]   <- meta
  print(paste(rep, ":", ncol(counts), "nuclei,", nrow(counts), "windows"))

  rm(rep_data)
  gc()
}


# ---------- 2. combine into one matrix ----------
# replicates do not have exactly the same windows (a window with no cuts is simply missing),
# so first make the full list of windows, then place each replicate's counts in the right rows

all_windows <- unique(unlist(lapply(counts_per_rep, rownames)))

row_numbers    <- c()
column_numbers <- c()
values         <- c()
columns_before <- 0

for (rep in rep_list) {
  counts  <- counts_per_rep[[rep]]
  entries <- summary(counts)                 # table of non-zero entries: i (row), j (column), x (value)

  # row number of each entry in the full window list
  row_numbers    <- c(row_numbers, match(rownames(counts), all_windows)[entries$i])
  # column number in the merged matrix (this replicate's nuclei come after the previous ones)
  column_numbers <- c(column_numbers, entries$j + columns_before)
  values         <- c(values, entries$x)
  columns_before <- columns_before + ncol(counts)
}

all_nuclei <- unlist(lapply(counts_per_rep, colnames), use.names = FALSE)

merged_counts <- sparseMatrix(i = row_numbers, j = column_numbers, x = values,
                              dims = c(length(all_windows), length(all_nuclei)),
                              dimnames = list(all_windows, all_nuclei))

# metadata: keep only the columns every replicate has
shared_columns <- Reduce(intersect, lapply(meta_per_rep, colnames))
merged_meta    <- do.call(rbind, lapply(meta_per_rep, function(m) m[, shared_columns]))
rownames(merged_meta) <- merged_meta$cellID

rm(counts_per_rep, meta_per_rep, row_numbers, column_numbers, values)
gc()

print(paste("Merged matrix:", nrow(merged_counts), "windows x", ncol(merged_counts), "nuclei"))
print(table(merged_meta$rep))

soc <- list(counts = merged_counts, meta = merged_meta)
rm(merged_counts)
gc()


# ---------- 3. clean the merged matrix ----------
# same settings as step 03:
# min.c = nuclei need at least 1,000 open windows
# min.t = windows must be open in at least 0.1% of nuclei
# max.t = drop the 0.5% most-open windows (usually artefacts)

soc <- cleanData(soc, min.c = 1000, min.t = 0.001, max.t = 0.005, verbose = TRUE)
soc$meta <- soc$meta[colnames(soc$counts), ]
print(paste("After cleaning:", nrow(soc$counts), "windows x", ncol(soc$counts), "nuclei"))


# ---------- 4. TF-IDF normalisation (same as step 03) ----------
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


# ---------- 5. SVD ----------

soc <- reduceDims(soc, method = "SVD", n.pcs = number_of_components, cor.max = 0.4,
                  num.var = NULL, verbose = TRUE)

svd_before_harmony <- soc$PCA


# ---------- 6. Harmony: remove replicate differences ----------
# Harmony adjusts the SVD components so nuclei of the same cell type from different
# replicates sit together, instead of each replicate forming its own island

harmony_components <- RunHarmony(soc$PCA, soc$meta[rownames(soc$PCA), ], vars_use = "rep")
soc$PCA <- harmony_components


# ---------- 7. UMAP + clustering ----------

# UMAP before Harmony (only for the comparison plot)
before <- list(PCA = svd_before_harmony, meta = soc$meta)
before <- projectUMAP(before, metric = "correlation", k.near = 15)
umap_before_harmony <- before$UMAP
rm(before)

# UMAP and clusters after Harmony (the ones we use)
soc <- projectUMAP(soc, metric = "correlation", k.near = 15)
soc <- callClusters(soc, res = resolution, verbose = TRUE)

clusters <- soc$Clusters    # one row per nucleus: rep, umap1, umap2, LouvainClusters, ...
print(paste("Number of clusters:", length(unique(clusters$LouvainClusters))))
print(table(clusters$LouvainClusters))


# ---------- 8. plots ----------

# (a) did Harmony mix the replicates?  before vs after, coloured by replicate
umap_before_harmony$rep <- soc$meta[rownames(umap_before_harmony), "rep"]

before_plot <- ggplot(umap_before_harmony, aes(x = umap1, y = umap2, colour = rep)) +
  geom_point(size = 0.2) +
  labs(title = paste(tissue, "scATAC - before Harmony"), colour = "replicate") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme_classic()

after_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = rep)) +
  geom_point(size = 0.2) +
  labs(title = paste(tissue, "scATAC - after Harmony"), colour = "replicate") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme_classic()

ggsave(file.path(output_folder, "umap_by_replicate_before_harmony.png"), before_plot, width = 7, height = 6)
ggsave(file.path(output_folder, "umap_by_replicate_after_harmony.png"),  after_plot,  width = 7, height = 6)

# (b) clusters
cluster_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = factor(LouvainClusters))) +
  geom_point(size = 0.2) +
  labs(title = paste(tissue, "scATAC (Wm82.a6) - all replicates"), colour = "cluster") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme_classic()

ggsave(file.path(output_folder, "umap_clusters.png"), cluster_plot, width = 8, height = 6)

# (c) quality: no cluster should be just "low-depth" or "low-TSS" nuclei
clusters$log10_tn5_cuts <- log10(clusters$total)
clusters$tss_fraction   <- clusters$tss / clusters$total

depth_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = log10_tn5_cuts)) +
  geom_point(size = 0.2) +
  scale_colour_viridis_c() +
  labs(title = paste(tissue, "- log10 Tn5 cuts per nucleus")) +
  theme_classic()

tss_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = tss_fraction)) +
  geom_point(size = 0.2) +
  scale_colour_viridis_c() +
  labs(title = paste(tissue, "- fraction of cuts near TSS")) +
  theme_classic()

ggsave(file.path(output_folder, "umap_depth.png"), depth_plot, width = 7, height = 6)
ggsave(file.path(output_folder, "umap_tss.png"),   tss_plot,   width = 7, height = 6)


# ---------- 9. tables and saved object ----------

# nuclei per cluster, split by replicate (a cluster from only one replicate is suspicious)
nuclei_per_cluster <- as.data.frame.matrix(table(clusters$LouvainClusters, clusters$rep))
nuclei_per_cluster <- data.frame(cluster = rownames(nuclei_per_cluster), nuclei_per_cluster,
                                 total = rowSums(nuclei_per_cluster))
write.csv(nuclei_per_cluster, file.path(output_folder, "nuclei_per_cluster_per_rep.csv"), row.names = FALSE)

write.csv(clusters, file.path(output_folder, "nuclei_table.csv"), row.names = FALSE)

soc$PCA_before_harmony <- svd_before_harmony
parts_to_save <- c("counts", "meta", "residuals", "PCA", "PCA_before_harmony", "UMAP", "Clusters",
                   "norm_method", "rdMethod")
parts_to_save <- intersect(parts_to_save, names(soc))
saveRDS(soc[parts_to_save], file.path(output_folder, paste0(tissue, "_merged.socrates.rds")))

print("Done.")
