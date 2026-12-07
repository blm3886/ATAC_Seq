# 03_cluster_markers.R
#
# Goal: find the cell types in one tissue's snRNA data (works for any tissue).
#
#   1. find this tissue's snRNA replicates in samples.tsv and load Cell Ranger's nuclei
#   2. QC: remove low-quality nuclei
#   3. normalise, merge, correct replicate differences (Harmony)
#   4. cluster + UMAP
#   5. marker genes per cluster (differential expression: each cluster vs all others)
#   6. add the Arabidopsis best hit + description to every marker gene,
#      so we can recognise cell types (e.g. SCARECROW -> endodermis)
#
# How to run:
#   Rscript 03_cluster_markers.R <Tissue> [cluster_resolution]
#
# Examples:
#   /data1/bfernando/conda_envs/scintegrate/bin/Rscript 03_cluster_markers.R Root
#   /data1/bfernando/conda_envs/scintegrate/bin/Rscript 03_cluster_markers.R Nodule 0.8
#
# Tissue names are the ones in samples.tsv (Root, Nodule, Hypocotyl, CS_seeds, ...).
# Output folder: snRNA_analysis/03_clusters/<Tissue>/
#
# Saved results (besides plots and marker tables):
#   objects/1_after_qc.rds              Seurat object after QC (raw counts only)
#   objects/2_normalised_harmony.rds    + normalised data, PCA, Harmony
#   objects/3_clustered.rds             + clusters + UMAP (final object, use this one)
#   normalised_matrix/                  normalised expression, genes x nuclei (matrix.mtx + genes.tsv + barcodes.tsv)
#   embeddings_pca_harmony.csv          PCA and Harmony coordinates per nucleus
#   nuclei_table.csv                    one row per nucleus: replicate, QC numbers, cluster, UMAP x/y

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(patchwork)


# ---------- inputs from the command line ----------

inputs <- commandArgs(trailingOnly = TRUE)

if (length(inputs) < 1) {
  stop("Usage: Rscript 03_cluster_markers.R <Tissue> [cluster_resolution]")
}

tissue <- inputs[1]

cluster_resolution <- 0.5                      # default: higher = more, smaller clusters
if (length(inputs) >= 2) {
  cluster_resolution <- as.numeric(inputs[2])
}


# ---------- settings ----------

project_folder <- "/data2/bfernando/ATAC_Seq"
samples_file   <- file.path(project_folder, "samples.tsv")

# Phytozome gene descriptions (Arabidopsis best hit for every soybean gene)
annotation_file <- "/data1/bfernando/RNASeq/genome/soybean/Wm82a6/Phytozome_a6/Phytozome/PhytozomeV14/Gmax/Wm82.a6.v1/annotation/Gmax_880_Wm82.a6.v1.P14.annotation_info.txt.gz"

output_folder <- file.path(project_folder, "snRNA_analysis", "03_clusters", tissue)
objects_folder <- file.path(output_folder, "objects")
dir.create(objects_folder, showWarnings = FALSE, recursive = TRUE)

# QC thresholds (similar to the paper's)
min_umis       <- 500     # fewer RNA molecules -> broken nucleus / debris
max_umis       <- 20000   # many more -> possibly two nuclei in one droplet
min_genes      <- 250
min_complexity <- 0.85    # log10(genes) / log10(UMIs); low = a few genes dominate (bad nucleus)

# clustering settings
number_of_pcs <- 30

print(paste("Tissue:", tissue, "| cluster resolution:", cluster_resolution))


# ---------- 1. find and load this tissue's replicates ----------

samples <- read.delim(samples_file)
replicates <- samples$rep[samples$assay == "snRNA" & samples$tissue == tissue]

if (length(replicates) == 0) {
  stop(paste("No snRNA samples for", tissue, "in samples.tsv. Check the spelling."))
}
print(paste("Replicates in samples.tsv:", paste(replicates, collapse = ", ")))

load_replicate <- function(rep_name) {
  # Cell Ranger output, e.g. snRNA/Root/rep3/Root_snRNA_rep3_cellranger/outs
  cellranger_folder <- file.path(project_folder, "snRNA", tissue, rep_name,
                                 paste0(tissue, "_snRNA_", rep_name, "_cellranger"), "outs")
  matrix_folder <- file.path(cellranger_folder, "filtered_feature_bc_matrix")

  if (!dir.exists(matrix_folder)) {
    print(paste("  skipping", rep_name, "- not mapped yet:", matrix_folder))
    return(NULL)
  }

  counts <- Read10X(matrix_folder)
  nuclei <- CreateSeuratObject(counts = counts, project = rep_name, min.cells = 3, min.features = 100)
  nuclei$replicate <- rep_name
  nuclei <- RenameCells(nuclei, add.cell.id = rep_name)   # e.g. rep3_AAACCC...-1
  print(paste("  ", rep_name, ":", ncol(nuclei), "nuclei loaded"))
  return(nuclei)
}

replicate_objects <- list()
for (rep_name in replicates) {
  nuclei <- load_replicate(rep_name)
  if (!is.null(nuclei)) {
    replicate_objects[[rep_name]] <- nuclei
  }
}

if (length(replicate_objects) == 0) {
  stop("None of the replicates has Cell Ranger output yet.")
}

# merge all replicates into one object
if (length(replicate_objects) == 1) {
  nuclei_all <- replicate_objects[[1]]
} else {
  nuclei_all <- merge(replicate_objects[[1]], y = replicate_objects[-1])
}

# merge keeps each replicate in a separate "layer"; join them into one matrix
nuclei_all <- JoinLayers(nuclei_all)

# complexity score for each nucleus
nuclei_all$complexity <- log10(nuclei_all$nFeature_RNA) / log10(nuclei_all$nCount_RNA)


# ---------- 2. QC ----------

qc_plot <- VlnPlot(nuclei_all, features = c("nCount_RNA", "nFeature_RNA", "complexity"),
                   group.by = "replicate", pt.size = 0, ncol = 3)
ggsave(file.path(output_folder, "qc_before_filtering.png"), qc_plot, width = 12, height = 5)

nuclei_before <- table(nuclei_all$replicate)

nuclei_all <- subset(nuclei_all, subset =
                       nCount_RNA   >= min_umis  &
                       nCount_RNA   <= max_umis  &
                       nFeature_RNA >= min_genes &
                       complexity   >  min_complexity)

nuclei_after <- table(nuclei_all$replicate)

qc_table <- data.frame(
  replicate     = names(nuclei_before),
  nuclei_before = as.numeric(nuclei_before),
  nuclei_after  = as.numeric(nuclei_after[names(nuclei_before)])
)
print(qc_table)
write.csv(qc_table, file.path(output_folder, "qc_nuclei_counts.csv"), row.names = FALSE)

# save: nuclei that passed QC (raw counts)
saveRDS(nuclei_all, file.path(objects_folder, "1_after_qc.rds"))


# ---------- 3. normalise + correct replicate differences ----------

nuclei_all <- NormalizeData(nuclei_all)                       # counts -> log-normalised expression
nuclei_all <- FindVariableFeatures(nuclei_all, nfeatures = 3000)

nuclei_all <- ScaleData(nuclei_all) #scaled value = (value − gene's mean across nuclei) / gene's standard deviation
nuclei_all <- RunPCA(nuclei_all, npcs = 50)

elbow_plot <- ElbowPlot(nuclei_all, ndims = 50)               # how many PCs carry signal
ggsave(file.path(output_folder, "pca_elbow.png"), elbow_plot, width = 6, height = 4)

# Harmony removes differences that come only from the replicate (batch), keeps biology.
# It needs at least 2 replicates; with 1 replicate we use the PCA directly.
if (length(replicate_objects) >= 2) {
  nuclei_all <- RunHarmony(nuclei_all, group.by.vars = "replicate")
  reduction_to_use <- "harmony"
} else {
  reduction_to_use <- "pca"
}

# save: normalised object
saveRDS(nuclei_all, file.path(objects_folder, "2_normalised_harmony.rds"))

# save: normalised expression as plain files (genes x nuclei, sparse "Matrix Market" format,
# same layout as Cell Ranger's output, so other tools / Python can read it)
normalised_folder <- file.path(output_folder, "normalised_matrix")
dir.create(normalised_folder, showWarnings = FALSE)

normalised_matrix <- LayerData(nuclei_all, assay = "RNA", layer = "data")
Matrix::writeMM(normalised_matrix, file.path(normalised_folder, "matrix.mtx"))
writeLines(rownames(normalised_matrix), file.path(normalised_folder, "genes.tsv"))
writeLines(colnames(normalised_matrix), file.path(normalised_folder, "barcodes.tsv"))

# save: PCA (and Harmony) coordinates of every nucleus
embeddings <- Embeddings(nuclei_all, reduction = "pca")
if (reduction_to_use == "harmony") {
  embeddings <- cbind(embeddings, Embeddings(nuclei_all, reduction = "harmony"))
}
write.csv(embeddings, file.path(output_folder, "embeddings_pca_harmony.csv"))


# ---------- 4. cluster + UMAP ----------

nuclei_all <- FindNeighbors(nuclei_all, reduction = reduction_to_use, dims = 1:number_of_pcs)
nuclei_all <- FindClusters(nuclei_all, resolution = cluster_resolution)
nuclei_all <- RunUMAP(nuclei_all, reduction = reduction_to_use, dims = 1:number_of_pcs)

cluster_counts <- as.data.frame.matrix(table(nuclei_all$seurat_clusters, nuclei_all$replicate))
print("Nuclei per cluster and replicate:")
print(cluster_counts)
write.csv(cluster_counts, file.path(output_folder, "nuclei_per_cluster.csv"))

umap_clusters  <- DimPlot(nuclei_all, group.by = "seurat_clusters", label = TRUE) +
  ggtitle(paste(tissue, "snRNA - clusters"))
umap_replicate <- DimPlot(nuclei_all, group.by = "replicate") +
  ggtitle(paste(tissue, "snRNA - replicate (should be mixed)"))
umap_quality   <- FeaturePlot(nuclei_all, features = c("nCount_RNA", "nFeature_RNA"))

ggsave(file.path(output_folder, "umap_clusters.png"),  umap_clusters,  width = 7, height = 6)
ggsave(file.path(output_folder, "umap_replicate.png"), umap_replicate, width = 7, height = 6)
ggsave(file.path(output_folder, "umap_quality.png"),   umap_quality,   width = 12, height = 5)

# save: one row per nucleus with its replicate, QC numbers, cluster and UMAP position
umap_coordinates <- Embeddings(nuclei_all, reduction = "umap")

nuclei_table <- data.frame(
  nucleus    = colnames(nuclei_all),
  replicate  = nuclei_all$replicate,
  umis       = nuclei_all$nCount_RNA,
  genes      = nuclei_all$nFeature_RNA,
  complexity = nuclei_all$complexity,
  cluster    = nuclei_all$seurat_clusters,
  umap_x     = umap_coordinates[, 1],
  umap_y     = umap_coordinates[, 2]
)
write.csv(nuclei_table, file.path(output_folder, "nuclei_table.csv"), row.names = FALSE)

# save: clustered object
saveRDS(nuclei_all, file.path(objects_folder, "3_clustered.rds"))


# ---------- 5. marker genes (differential expression) ----------
# For each cluster: which genes are higher in this cluster than in all other nuclei?
#   only.pos        = only genes that go UP in the cluster
#   min.pct         = gene must be detected in at least 25% of the cluster's nuclei
#   logfc.threshold = at least ~1.4x higher (log2 fold change 0.5)

markers <- FindAllMarkers(nuclei_all,
                          only.pos        = TRUE,
                          min.pct         = 0.25,
                          logfc.threshold = 0.5)

markers <- markers[markers$p_val_adj < 0.05, ]
print(paste("Significant marker genes:", nrow(markers)))


# ---------- 6. add Arabidopsis best hit + description ----------

annotation <- read.delim(gzfile(annotation_file), quote = "", comment.char = "")

# one row per gene (the annotation has one row per transcript)
annotation <- annotation[!duplicated(annotation$locusName), ]
annotation <- annotation[, c("locusName", "Best.hit.arabi.name", "Best.hit.arabi.defline")]
colnames(annotation) <- c("gene", "arabidopsis_best_hit", "arabidopsis_description")

markers <- left_join(markers, annotation, by = "gene")

write.csv(markers, file.path(output_folder, "markers_all_clusters.csv"), row.names = FALSE)

# top 10 markers per cluster (by fold change) -- the table to read first
top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

write.csv(top10, file.path(output_folder, "markers_top10_per_cluster.csv"), row.names = FALSE)

# dot plot: top 3 markers of each cluster across all clusters
top3_genes <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 3) %>%
  pull(gene) %>%
  unique()

marker_dotplot <- DotPlot(nuclei_all, features = top3_genes) +
  RotatedAxis() +
  ggtitle(paste(tissue, "- top 3 marker genes per cluster"))
ggsave(file.path(output_folder, "markers_top3_dotplot.png"), marker_dotplot, width = 22, height = 7)


print(paste("Done. Results in", output_folder))
