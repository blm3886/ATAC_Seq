# 03_compare_accessibility_models.R
#
# Question: which part of the DNA around a gene best predicts its expression?
#           (promoter of different sizes, gene body, both, or distance-weighted)
#
# Idea:
#   1. cut the genome around every gene into PIECES:
#        - the gene body
#        - cut upstream of the gene start:  0-500, 500-1k, 1-2k, 2-3k, 3-5k, 5-10k bp
#        - cut downstream of the gene end:  0-1k, 1-2k, 2-5k, 5-10k bp
#   2. count ATAC fragments in each piece, per cell type
#   3. build each MODEL by adding pieces, e.g. "promoter 1 kb" = ring 0-500 + ring 500-1k
#   4. for each model: correlate accessibility with RNA expression across cell types,
#      gene by gene (held-out variable genes, same as script 02)
#   5. compare the models
#
# Needs the outputs of 01 and 02 (run those first):
#   integration/<Tissue>/atac_predicted_rna_clusters.csv   (cell type of each ATAC nucleus)
#   integration/<Tissue>/pseudobulk_rna_log2cpm.csv        (RNA expression per cell type)
#   integration/<Tissue>/gene_correlations_atac_vs_rna.csv (which genes were held out)
#
# Output: /data2/bfernando/ATAC_Seq/accessibility_models/<Tissue>/
#
# usage:  Rscript 03_compare_accessibility_models.R <Tissue>
#   e.g.  /data1/bfernando/conda_envs/scintegrate/bin/Rscript integration/03_compare_accessibility_models.R Root

library(Signac)
library(GenomicRanges)
library(rtracklayer)
library(Matrix)
library(ggplot2)
library(parallel)


# ---------- settings ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]

project_folder <- "/data2/bfernando/ATAC_Seq"
input_folder   <- file.path(project_folder, "integration", tissue)
output_folder  <- file.path(project_folder, "accessibility_models", tissue)
dir.create(file.path(output_folder, "piece_counts"), recursive = TRUE, showWarnings = FALSE)

gene_file   <- file.path(project_folder, "reference", "Wm82a6_phytozome.Chr.gene.gff3")
genome_file <- file.path(project_folder, "reference", "Gmax_Wm82a6.withOrganelles.fasta.fai")

upstream_edges   <- c(0, 500, 1000, 2000, 3000, 5000, 10000)   #  borders upstream of the gene start (bp)
downstream_edges <- c(0, 1000, 2000, 5000, 10000)              #  borders downstream of the gene end (bp)
decay_bp         <- 5000   # distance-weighted model: weight halves roughly every 3.5 kb (weight = exp(-distance / 5000))
neighbour_bp     <- 3000   # a gene is "isolated" if no other gene lies within 3 kb upstream
cores            <- 6      # pieces are counted in parallel


# ---------- 1. genes ----------

gene_table <- import(gene_file)
gene_table <- gene_table[gene_table$type == "gene"]
genes <- granges(gene_table)                     # keep only coordinates
names(genes) <- gene_table$Name                  # gene IDs, e.g. Glyma.01G000100

# chromosome lengths, so rings cannot run past the chromosome end
genome <- read.delim(genome_file, header = FALSE)
seqlengths(genes) <- genome$V2[match(seqlevels(genes), genome$V1)]


# ---------- 2. cut the DNA into pieces ----------

# a cut upstream of the gene start, from "from_bp" to "to_bp" away
# (promoters() and resize() know which side is upstream from the strand)
upstream_ring <- function(from_bp, to_bp) {
  ring <- suppressWarnings(promoters(genes, upstream = to_bp, downstream = 0))  # the whole stretch before the gene start
  ring <- suppressWarnings(resize(ring, width = to_bp - from_bp, fix = "start")) # keep only the far part
  ring <- trim(ring)
  ring[width(ring) > 0]                                           # drop rings that fell off the chromosome end
}

# a ring downstream of the gene end
downstream_ring <- function(from_bp, to_bp) {
  ring <- suppressWarnings(flank(genes, width = to_bp, start = FALSE))          # the whole stretch after the gene end
  ring <- suppressWarnings(resize(ring, width = to_bp - from_bp, fix = "end"))   # keep only the far part
  ring <- trim(ring)
  ring[width(ring) > 0]
}

pieces <- list(gene_body = genes)
for (i in 1:(length(upstream_edges) - 1)) {
  piece_name <- paste0("up_", upstream_edges[i], "_", upstream_edges[i + 1])
  pieces[[piece_name]] <- upstream_ring(upstream_edges[i], upstream_edges[i + 1])
}
for (i in 1:(length(downstream_edges) - 1)) {
  piece_name <- paste0("down_", downstream_edges[i], "_", downstream_edges[i + 1])
  pieces[[piece_name]] <- downstream_ring(downstream_edges[i], downstream_edges[i + 1])
}
print(paste("Pieces:", paste(names(pieces), collapse = ", ")))


# ---------- 3. ATAC nuclei and their cell types (from script 02) ----------

rna_pseudobulk <- as.matrix(read.csv(file.path(input_folder, "pseudobulk_rna_log2cpm.csv"),
                                     row.names = 1, check.names = FALSE))
cell_types <- colnames(rna_pseudobulk)

atac_nuclei <- read.csv(file.path(input_folder, "atac_predicted_rna_clusters.csv"))
atac_nuclei <- atac_nuclei[atac_nuclei$confident &
                           as.character(atac_nuclei$predicted_rna_cluster) %in% cell_types, ]
atac_nuclei$cell_type <- as.character(atac_nuclei$predicted_rna_cluster)
atac_nuclei$barcode   <- sub("^[^_]*_", "", atac_nuclei$nucleus)   # "rep3_AAAC...-1" -> "AAAC...-1"
print(paste("ATAC nuclei used:", nrow(atac_nuclei), "in", length(cell_types), "cell types"))

# library size per cell type: all Tn5 cuts of its nuclei (the same for every model, so models are comparable)
merged_nuclei <- read.csv(file.path(project_folder, "scATAC", tissue, "merged", "nuclei_table.csv"))
atac_nuclei$total_cuts <- merged_nuclei$total[match(atac_nuclei$nucleus, merged_nuclei$cellID)]
library_size <- as.vector(tapply(atac_nuclei$total_cuts, atac_nuclei$cell_type, sum)[cell_types])


# ---------- 4. count fragments in each piece, per cell type ----------

count_piece <- function(regions) {

  region_names <- paste(seqnames(regions), start(regions), end(regions), sep = "-")
  per_cell_type <- matrix(0, nrow = length(regions), ncol = length(cell_types),
                          dimnames = list(names(regions), cell_types))

  for (rep in unique(atac_nuclei$rep)) {
    nuclei_rep     <- atac_nuclei[atac_nuclei$rep == rep, ]
    fragments_file <- file.path(project_folder, "scATAC", tissue, rep,
                                paste0(tissue, "_", rep, "_cellranger"), "outs", "fragments.tsv.gz")

    # fragments per region per nucleus
    fragments <- CreateFragmentObject(fragments_file, cells = nuclei_rep$barcode, validate.fragments = FALSE)
    counts <- FeatureMatrix(fragments, features = regions, cells = nuclei_rep$barcode, verbose = FALSE)
    rownames(counts) <- names(regions)[match(rownames(counts), region_names)]

    # add up the nuclei of each cell type
    nucleus_cell_type <- factor(nuclei_rep$cell_type[match(colnames(counts), nuclei_rep$barcode)],
                                levels = cell_types)
    membership <- sparse.model.matrix(~ 0 + nucleus_cell_type)      # nuclei x cell types (1 = belongs)
    summed <- as.matrix(counts %*% membership)
    summed <- summed[!is.na(rownames(summed)), , drop = FALSE]     # skip rows without a gene name

    per_cell_type[rownames(summed), ] <- per_cell_type[rownames(summed), ] + summed
  }
  per_cell_type
}

piece_file <- function(piece_name) file.path(output_folder, "piece_counts", paste0(piece_name, ".csv"))

# put a table into the full gene list (genes whose slice fell off the chromosome end get 0),
# so every piece has exactly the same rows and pieces can be added together
all_genes <- function(counts) {
  full <- matrix(0, nrow = length(genes), ncol = length(cell_types),
                 dimnames = list(names(genes), cell_types))
  shared <- intersect(rownames(counts), names(genes))
  full[shared, ] <- counts[shared, cell_types]
  full
}

# pieces already counted in an earlier run are read from their file (saves a lot of time)
piece_counts <- list()
for (piece_name in names(pieces)) {
  if (file.exists(piece_file(piece_name))) {
    saved <- as.matrix(read.csv(piece_file(piece_name), row.names = 1, check.names = FALSE))
    piece_counts[[piece_name]] <- all_genes(saved)
  }
}

# count the missing pieces, several at the same time
pieces_to_count <- setdiff(names(pieces), names(piece_counts))
print(paste("Pieces to count:", length(pieces_to_count)))
new_counts <- mclapply(pieces[pieces_to_count], count_piece, mc.cores = cores)

for (piece_name in pieces_to_count) {
  result <- new_counts[[piece_name]]
  # a parallel worker can die without an error message: count that piece again, on its own
  if (!is.matrix(result)) {
    print(paste("Parallel counting failed for", piece_name, "- counting it again"))
    result <- count_piece(pieces[[piece_name]])
  }
  piece_counts[[piece_name]] <- all_genes(result)
  write.csv(piece_counts[[piece_name]], piece_file(piece_name))
}


# ---------- 5. build the models by adding pieces ----------

up <- function(from_bp, to_bp) piece_counts[[paste0("up_", from_bp, "_", to_bp)]]

models <- list(
  promoter_500             = up(0, 500),
  promoter_1kb             = up(0, 500) + up(500, 1000),
  promoter_2kb             = up(0, 500) + up(500, 1000) + up(1000, 2000),
  promoter_3kb             = up(0, 500) + up(500, 1000) + up(1000, 2000) + up(2000, 3000),
  gene_body                = piece_counts$gene_body,
  promoter_500_plus_body   = up(0, 500) + piece_counts$gene_body,
  promoter_2kb_plus_body   = up(0, 500) + up(500, 1000) + up(1000, 2000) + piece_counts$gene_body
)

# distance-weighted: gene body counts fully, each ring counts less the further away it is
distance_weighted <- piece_counts$gene_body
for (piece_name in setdiff(names(piece_counts), "gene_body")) {
  edges    <- as.numeric(strsplit(piece_name, "_")[[1]][2:3])  # e.g. "up_1000_2000" -> 1000, 2000
  middle   <- mean(edges)
  weight   <- exp(-middle / decay_bp)
  distance_weighted <- distance_weighted + weight * piece_counts[[piece_name]]
}
models$distance_weighted <- distance_weighted

# also score each upstream ring on its own: where does the useful signal sit?
for (piece_name in grep("^up_", names(piece_counts), value = TRUE)) {
  models[[paste0("ring_", piece_name)]] <- piece_counts[[piece_name]]
}

# normalise: counts per million cuts of the cell type, then log2
normalise <- function(counts) log2(t(t(counts) / library_size) * 1e6 + 1)
models <- lapply(models, normalise)


# ---------- 6. correlation with RNA, gene by gene ----------

# held-out variable genes from script 02 (never used for label transfer)
previous   <- read.csv(file.path(input_folder, "gene_correlations_atac_vs_rna.csv"))
test_genes <- previous$gene[previous$group == "variable genes (held out)"]
test_genes <- intersect(test_genes, rownames(rna_pseudobulk))

# gene information: isolated (no other gene within 3 kb upstream)? gene length?
upstream_3kb <- trim(suppressWarnings(promoters(genes, upstream = neighbour_bp, downstream = 0)))
hits <- findOverlaps(upstream_3kb, genes, ignore.strand = TRUE)
hits <- hits[queryHits(hits) != subjectHits(hits)]                  # ignore the gene itself
genes_with_neighbour <- unique(names(genes)[queryHits(hits)])

correlations <- data.frame(gene        = test_genes,
                           isolated    = !(test_genes %in% genes_with_neighbour),
                           gene_length = width(genes[test_genes]))

correlate <- function(atac_values, rna_values) {
  if (sd(atac_values) == 0 || sd(rna_values) == 0) return(NA)
  cor(atac_values, rna_values)
}

for (model_name in names(models)) {
  atac <- models[[model_name]]
  correlations[[model_name]] <- sapply(test_genes, function(g) correlate(atac[g, ], rna_pseudobulk[g, ]))
}

# random baseline: the best-known model, with cell types shuffled
set.seed(1)
correlations$shuffled_baseline <- sapply(test_genes, function(g)
  correlate(sample(models$promoter_500_plus_body[g, ]), rna_pseudobulk[g, ]))

write.csv(correlations, file.path(output_folder, "correlations_per_gene.csv"), row.names = FALSE)


# ---------- 7. summary table ----------

model_names <- c(names(models), "shuffled_baseline")
summary_table <- data.frame(model = model_names)
summary_table$median_all_genes      <- sapply(model_names, function(m) median(correlations[[m]], na.rm = TRUE))
summary_table$median_isolated_genes <- sapply(model_names, function(m) median(correlations[[m]][correlations$isolated], na.rm = TRUE))
summary_table$fraction_above_0.5    <- sapply(model_names, function(m) mean(correlations[[m]] > 0.5, na.rm = TRUE))
summary_table[, -1] <- round(summary_table[, -1], 3)
print(summary_table)
write.csv(summary_table, file.path(output_folder, "model_summary.csv"), row.names = FALSE)


# ---------- 8. plots ----------

# (a) all models side by side: all held-out genes, and isolated genes only
main_models <- c("promoter_500", "promoter_1kb", "promoter_2kb", "promoter_3kb", "gene_body",
                 "promoter_500_plus_body", "promoter_2kb_plus_body", "distance_weighted", "shuffled_baseline")

plot_table <- data.frame()
for (m in main_models) {
  plot_table <- rbind(plot_table,
    data.frame(model = m, genes = "all held-out genes", correlation = correlations[[m]]),
    data.frame(model = m, genes = "isolated genes only", correlation = correlations[[m]][correlations$isolated]))
}
plot_table$model <- factor(plot_table$model, levels = main_models)

comparison_plot <- ggplot(plot_table, aes(x = model, y = correlation, fill = genes)) +
  geom_boxplot(outlier.size = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = paste(tissue, "- which accessibility model best follows expression?"),
       subtitle = "one correlation per gene (held-out variable genes), across cell types",
       x = "", y = "correlation (ATAC vs RNA)", fill = "") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(output_folder, "model_comparison.png"), comparison_plot, width = 10, height = 6)

# (b) upstream rings on their own: how far upstream is the signal?
ring_table <- data.frame()
for (i in 1:(length(upstream_edges) - 1)) {
  m <- paste0("ring_up_", upstream_edges[i], "_", upstream_edges[i + 1])
  ring_table <- rbind(ring_table,
    data.frame(ring = paste0(upstream_edges[i], "-", upstream_edges[i + 1]), order = i,
               genes = c("all held-out genes", "isolated genes only"),
               median_correlation = c(median(correlations[[m]], na.rm = TRUE),
                                      median(correlations[[m]][correlations$isolated], na.rm = TRUE))))
}
ring_table$ring <- factor(ring_table$ring, levels = unique(ring_table$ring[order(ring_table$order)]))

ring_plot <- ggplot(ring_table, aes(x = ring, y = median_correlation, colour = genes, group = genes)) +
  geom_line() +
  geom_point(size = 2) +
  labs(title = paste(tissue, "- signal by distance upstream of the gene start"),
       x = "upstream ring (bp from gene start)", y = "median correlation with RNA", colour = "") +
  theme_classic()
ggsave(file.path(output_folder, "upstream_ring_profile.png"), ring_plot, width = 7, height = 4.5)

print("Done.")
