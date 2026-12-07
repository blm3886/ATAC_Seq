# 02_atac_rna_correlation.R
#
# Question: how well does chromatin accessibility (ATAC) predict gene expression (RNA)
#           across cell types?  Which genes agree, which do not?
#
# Our ATAC and RNA come from DIFFERENT nuclei, so we compare cell types, not single nuclei:
#
#   1. give every ATAC nucleus an RNA cluster (label transfer, Seurat CCA)
#   2. per cell type: average expression (RNA) and average gene accessibility (ATAC)
#   3. per gene: correlation of expression vs accessibility across cell types
#   4. compare groups of genes: variable genes, other expressed genes, transcription factors,
#      and a "random" baseline (cell types shuffled)
#
# Fair test: label transfer itself uses genes whose accessibility matches expression.
# So the variable genes are split at random into two halves:
#   - "anchor" genes: used ONLY for label transfer
#   - "test" genes:   used ONLY to measure the correlation
#
# Needs:  integration/<Tissue>/gene_accessibility.rds        (01_gene_accessibility.R)
#         scATAC/<Tissue>/merged/<Tissue>_merged.socrates.rds (scripts/socrates/05_merge_reps.R)
#         snRNA_analysis/03_clusters/<Tissue>/objects/3_clustered.rds
#         snRNA_analysis/03_clusters/<Tissue>/cluster_labels.csv (optional: cell-type names)
#
# usage:  Rscript 02_atac_rna_correlation.R <Tissue>
#   e.g.  /data1/bfernando/conda_envs/scintegrate/bin/Rscript integration/02_atac_rna_correlation.R Root

library(Seurat)
library(Matrix)
library(ggplot2)


# ---------- settings ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]

project_folder <- "/data2/bfernando/ATAC_Seq"
output_folder  <- file.path(project_folder, "integration", tissue)
rna_folder     <- file.path(project_folder, "snRNA_analysis", "03_clusters", tissue)
annotation_file <- "/data1/bfernando/RNASeq/genome/soybean/Wm82a6/Phytozome_a6/Phytozome/PhytozomeV14/Gmax/Wm82.a6.v1/annotation/Gmax_880_Wm82.a6.v1.P14.annotation_info.txt.gz"

min_prediction_score <- 0.5   # keep ATAC nuclei whose RNA-cluster assignment is at least this confident
min_nuclei_per_type  <- 50    # a cell type needs this many nuclei in BOTH ATAC and RNA
min_rna_fraction     <- 0.05  # "expressed gene" = detected in at least 5% of RNA nuclei

set.seed(1)                   # the random gene split and shuffles give the same result every run


# ---------- 1. load data ----------

rna <- readRDS(file.path(rna_folder, "objects", "3_clustered.rds"))
rna_counts <- LayerData(rna, assay = "RNA", layer = "counts")
print(paste("RNA:", ncol(rna), "nuclei"))

gene_accessibility <- readRDS(file.path(output_folder, "gene_accessibility.rds"))

atac_merged <- readRDS(file.path(project_folder, "scATAC", tissue, "merged",
                                 paste0(tissue, "_merged.socrates.rds")))
atac_clusters <- atac_merged$Clusters          # nuclei kept after merging + clustering

# use only ATAC nuclei that are in the merged, clustered dataset
atac_nuclei <- intersect(colnames(gene_accessibility), rownames(atac_clusters))
gene_accessibility <- gene_accessibility[, atac_nuclei]
print(paste("ATAC:", length(atac_nuclei), "nuclei"))

# cell-type names (if the labels sheet is filled in), otherwise just the cluster numbers
cluster_names <- setNames(paste("cluster", levels(rna$seurat_clusters)), levels(rna$seurat_clusters))
labels_file <- file.path(rna_folder, "cluster_labels.csv")
if (file.exists(labels_file)) {
  labels <- read.csv(labels_file)
  has_label <- !is.na(labels$cell_type_label) & labels$cell_type_label != ""
  cluster_names[as.character(labels$cluster[has_label])] <-
    paste0(labels$cluster[has_label], ": ", labels$cell_type_label[has_label])
}


# ---------- 2. split the variable genes into "anchor" and "test" halves ----------

variable_genes <- intersect(VariableFeatures(rna), rownames(gene_accessibility))
variable_genes <- sample(variable_genes)                       # random order
half           <- floor(length(variable_genes) / 2)
anchor_genes   <- variable_genes[1:half]
test_genes     <- variable_genes[(half + 1):length(variable_genes)]
print(paste("Variable genes:", length(variable_genes), "| anchor:", length(anchor_genes),
            "| test:", length(test_genes)))


# ---------- 3. label transfer: which RNA cluster does each ATAC nucleus look like? ----------

atac <- CreateSeuratObject(gene_accessibility, assay = "ACC")
atac <- NormalizeData(atac)

# the merged ATAC components (SVD after Harmony) describe the ATAC nuclei for the transfer step
atac_svd <- atac_merged$PCA[atac_nuclei, ]
colnames(atac_svd) <- paste0("SVD_", 1:ncol(atac_svd))
atac[["svd"]] <- CreateDimReducObject(embeddings = atac_svd, key = "SVD_", assay = "ACC")

anchors <- FindTransferAnchors(reference = rna, query = atac,
                               reference.assay = "RNA", query.assay = "ACC",
                               features = anchor_genes, reduction = "cca")

predictions <- TransferData(anchorset = anchors, refdata = rna$seurat_clusters,
                            weight.reduction = atac[["svd"]], dims = 1:ncol(atac_svd))

atac_table <- data.frame(nucleus            = atac_nuclei,
                         rep                = atac_clusters[atac_nuclei, "rep"],
                         atac_cluster       = atac_clusters[atac_nuclei, "LouvainClusters"],
                         umap1              = atac_clusters[atac_nuclei, "umap1"],
                         umap2              = atac_clusters[atac_nuclei, "umap2"],
                         predicted_rna_cluster = predictions[atac_nuclei, "predicted.id"],
                         prediction_score   = predictions[atac_nuclei, "prediction.score.max"])
atac_table$confident <- atac_table$prediction_score >= min_prediction_score
atac_table$predicted_cell_type <- cluster_names[as.character(atac_table$predicted_rna_cluster)]
write.csv(atac_table, file.path(output_folder, "atac_predicted_rna_clusters.csv"), row.names = FALSE)

print(paste("Confident ATAC nuclei (score >=", min_prediction_score, "):",
            sum(atac_table$confident), "of", nrow(atac_table)))

# plot: how confident are the assignments?
score_plot <- ggplot(atac_table, aes(x = prediction_score)) +
  geom_histogram(bins = 50, fill = "grey40") +
  geom_vline(xintercept = min_prediction_score, colour = "red", linetype = "dashed") +
  labs(title = paste(tissue, "- label transfer confidence (RNA -> ATAC)"),
       x = "prediction score (1 = very confident)", y = "ATAC nuclei") +
  theme_classic()
ggsave(file.path(output_folder, "label_transfer_scores.png"), score_plot, width = 6, height = 4)

# plot: ATAC UMAP coloured by the transferred RNA cell type
umap_plot <- ggplot(atac_table[atac_table$confident, ],
                    aes(x = umap1, y = umap2, colour = predicted_cell_type)) +
  geom_point(size = 0.2) +
  labs(title = paste(tissue, "scATAC coloured by predicted RNA cell type"), colour = "") +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1)) +
  theme_classic()
ggsave(file.path(output_folder, "atac_umap_predicted_cell_types.png"), umap_plot, width = 11, height = 7)

# plot: do ATAC clusters (found on their own) match RNA cell types?
#       each ATAC cluster = one row; colour = fraction of its nuclei given each RNA cell type
confident_table <- atac_table[atac_table$confident, ]
overlap <- as.data.frame(prop.table(table(atac_cluster = confident_table$atac_cluster,
                                          rna_cell_type = confident_table$predicted_cell_type), 1))
overlap_plot <- ggplot(overlap, aes(x = rna_cell_type, y = factor(atac_cluster), fill = Freq)) +
  geom_tile() +
  scale_fill_viridis_c(name = "fraction of\nATAC cluster") +
  labs(title = paste(tissue, "- ATAC clusters vs predicted RNA cell types"),
       x = "predicted RNA cell type", y = "ATAC cluster") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(output_folder, "atac_clusters_vs_rna_cell_types.png"), overlap_plot, width = 11, height = 7)


# ---------- 4. pseudobulk: one average profile per cell type ----------
# sum the counts of all nuclei of a cell type, scale to counts-per-million, log2(+1)

make_pseudobulk <- function(counts, group) {
  group_matrix <- sparse.model.matrix(~ 0 + group)            # nuclei x groups (1 = belongs to group)
  colnames(group_matrix) <- sub("^group", "", colnames(group_matrix))
  summed <- as.matrix(counts %*% group_matrix)                 # genes x groups
  cpm    <- t(t(summed) / colSums(summed)) * 1e6
  log2(cpm + 1)
}

# cell types with enough nuclei in both assays
rna_nuclei_per_type  <- table(rna$seurat_clusters)
atac_nuclei_per_type <- table(confident_table$predicted_rna_cluster)
cell_types <- intersect(names(rna_nuclei_per_type)[rna_nuclei_per_type >= min_nuclei_per_type],
                        names(atac_nuclei_per_type)[atac_nuclei_per_type >= min_nuclei_per_type])
print(paste("Cell types compared:", length(cell_types)))

shared_genes <- intersect(rownames(rna_counts), rownames(gene_accessibility))

rna_keep  <- rna$seurat_clusters %in% cell_types
atac_keep <- confident_table$predicted_rna_cluster %in% cell_types

rna_pseudobulk  <- make_pseudobulk(rna_counts[shared_genes, rna_keep],
                                   factor(rna$seurat_clusters[rna_keep], levels = cell_types))
atac_pseudobulk <- make_pseudobulk(gene_accessibility[shared_genes, confident_table$nucleus[atac_keep]],
                                   factor(confident_table$predicted_rna_cluster[atac_keep], levels = cell_types))

write.csv(rna_pseudobulk,  file.path(output_folder, "pseudobulk_rna_log2cpm.csv"))
write.csv(atac_pseudobulk, file.path(output_folder, "pseudobulk_atac_log2cpm.csv"))


# ---------- 5. per gene: correlation across cell types ----------

# groups of genes to compare
rna_detected_fraction <- Matrix::rowMeans(rna_counts[shared_genes, ] > 0)
expressed_genes   <- shared_genes[rna_detected_fraction >= min_rna_fraction]
other_expressed   <- setdiff(expressed_genes, variable_genes)

annotation <- read.delim(annotation_file)
annotation <- annotation[!duplicated(annotation$locusName),
                         c("locusName", "Best.hit.arabi.name", "Best.hit.arabi.defline")]
# rough transcription-factor list, from the Arabidopsis best-hit description
tf_words <- "TRANSCRIPTION FACTOR|MYB|WRKY|NAC DOMAIN|BHLH|HOMEOBOX|MADS|AP2|ETHYLENE-RESPONSIVE|BZIP|GRAS|SCARECROW|TCP|DOF|GATA|HEAT STRESS TRANSCRIPTION"
tf_genes <- annotation$locusName[grepl(tf_words, annotation$Best.hit.arabi.defline, ignore.case = TRUE)]

genes_to_test <- unique(c(test_genes, other_expressed))

correlation_table <- data.frame(gene = genes_to_test)
correlation_table$group <- ifelse(correlation_table$gene %in% test_genes,
                                  "variable genes (held out)", "other expressed genes")
correlation_table$is_transcription_factor <- correlation_table$gene %in% tf_genes

correlation_table$correlation <- NA
correlation_table$correlation_shuffled <- NA
for (i in seq_len(nrow(correlation_table))) {
  gene <- correlation_table$gene[i]
  rna_values  <- rna_pseudobulk[gene, ]
  atac_values <- atac_pseudobulk[gene, ]
  if (sd(rna_values) > 0 && sd(atac_values) > 0) {
    correlation_table$correlation[i]          <- cor(rna_values, atac_values)
    # random baseline: same values, but the ATAC cell types shuffled
    correlation_table$correlation_shuffled[i] <- cor(rna_values, sample(atac_values))
  }
}

# how much does the gene vary between cell types? (helps to read the results)
correlation_table$rna_range_log2  <- apply(rna_pseudobulk[genes_to_test, ],  1, function(x) max(x) - min(x))
correlation_table$atac_range_log2 <- apply(atac_pseudobulk[genes_to_test, ], 1, function(x) max(x) - min(x))
correlation_table$rna_top_cell_type  <- cluster_names[cell_types[apply(rna_pseudobulk[genes_to_test, ],  1, which.max)]]
correlation_table$atac_top_cell_type <- cluster_names[cell_types[apply(atac_pseudobulk[genes_to_test, ], 1, which.max)]]

correlation_table <- merge(correlation_table, annotation, by.x = "gene", by.y = "locusName", all.x = TRUE)
correlation_table <- correlation_table[order(-correlation_table$correlation), ]
write.csv(correlation_table, file.path(output_folder, "gene_correlations_atac_vs_rna.csv"), row.names = FALSE)


# ---------- 6. summary + plots ----------

# long table for plotting: real correlations per group + the shuffled baseline
plot_table <- rbind(
  data.frame(group = correlation_table$group, correlation = correlation_table$correlation),
  data.frame(group = "variable genes, TFs only",
             correlation = correlation_table$correlation[correlation_table$group == "variable genes (held out)" &
                                                         correlation_table$is_transcription_factor]),
  data.frame(group = "random baseline (shuffled)",
             correlation = correlation_table$correlation_shuffled[correlation_table$group == "variable genes (held out)"]))
plot_table <- plot_table[!is.na(plot_table$correlation), ]

summary_table <- aggregate(correlation ~ group, data = plot_table,
                           FUN = function(x) c(genes = length(x), median = round(median(x), 2),
                                               fraction_above_0.5 = round(mean(x > 0.5), 2)))
summary_table <- do.call(data.frame, summary_table)
print(summary_table)
write.csv(summary_table, file.path(output_folder, "correlation_summary.csv"), row.names = FALSE)

distribution_plot <- ggplot(plot_table, aes(x = correlation, colour = group)) +
  geom_density(linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = paste(tissue, "- does accessibility follow expression across cell types?"),
       subtitle = paste("one correlation per gene, across", length(cell_types), "cell types"),
       x = "correlation (ATAC accessibility vs RNA expression)", y = "density of genes", colour = "") +
  theme_classic()
ggsave(file.path(output_folder, "correlation_distribution.png"), distribution_plot, width = 8, height = 5)

# per cell type: for the held-out variable genes, does "high in this cell type" agree between RNA and ATAC?
#   z-score each gene across cell types, then correlate RNA vs ATAC z-scores within each cell type
z_rna  <- t(scale(t(rna_pseudobulk[test_genes, ])))
z_atac <- t(scale(t(atac_pseudobulk[test_genes, ])))
ok_genes <- rowSums(is.na(z_rna)) == 0 & rowSums(is.na(z_atac)) == 0

cell_type_table <- data.frame(cluster    = cell_types,
                              cell_type  = cluster_names[cell_types],
                              rna_nuclei  = as.vector(rna_nuclei_per_type[cell_types]),
                              atac_nuclei = as.vector(atac_nuclei_per_type[cell_types]))
cell_type_table$agreement <- sapply(cell_types, function(ct) cor(z_rna[ok_genes, ct], z_atac[ok_genes, ct]))
write.csv(cell_type_table, file.path(output_folder, "agreement_per_cell_type.csv"), row.names = FALSE)

cell_type_plot <- ggplot(cell_type_table, aes(x = reorder(cell_type, agreement), y = agreement)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(title = paste(tissue, "- RNA/ATAC agreement per cell type"),
       subtitle = "held-out variable genes, z-scored across cell types",
       x = "", y = "correlation of RNA vs ATAC specificity") +
  theme_classic()
ggsave(file.path(output_folder, "agreement_per_cell_type.png"), cell_type_plot, width = 8, height = 6)

# examples: the 6 best-agreeing and 6 most-disagreeing held-out variable genes
held_out <- correlation_table[correlation_table$group == "variable genes (held out)" &
                              !is.na(correlation_table$correlation), ]
example_genes <- c(head(held_out$gene, 6), tail(held_out$gene, 6))

example_table <- data.frame()
for (gene in example_genes) {
  example_table <- rbind(example_table, data.frame(
    gene      = paste0(gene, "  r=", round(held_out$correlation[held_out$gene == gene], 2)),
    cell_type = cell_types,
    rna       = rna_pseudobulk[gene, ],
    atac      = atac_pseudobulk[gene, ]))
}
example_table$gene <- factor(example_table$gene, levels = unique(example_table$gene))

example_plot <- ggplot(example_table, aes(x = rna, y = atac)) +
  geom_point(colour = "steelblue") +
  geom_smooth(method = "lm", se = FALSE, colour = "grey50", linewidth = 0.5) +
  facet_wrap(~ gene, scales = "free", ncol = 6) +
  labs(title = paste(tissue, "- best (top row) and worst (bottom row) agreeing genes"),
       subtitle = "each dot = one cell type",
       x = "RNA expression (log2 CPM)", y = "ATAC accessibility (log2 CPM)") +
  theme_classic()
ggsave(file.path(output_folder, "example_genes.png"), example_plot, width = 12, height = 8)

print("Done.")
