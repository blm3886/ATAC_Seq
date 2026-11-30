# 01_root_rna_call_nuclei.R
#
# Goal: decide which barcodes are real nuclei in the root snRNA data.
#
# For each replicate (rep3, rep4) this script:
#   1. loads ALL barcodes (the "raw" matrix from Cell Ranger)
#   2. counts the UMIs (RNA molecules) in each barcode
#   3. finds the knee and inflection of the barcode-rank curve
#   4. prints a table: how many barcodes pass different UMI cutoffs
#   5. saves two plots so we can choose the cutoff by eye
#
# Nothing is filtered here. We only look, then pick a cutoff in the next script.
#
# How to run:
#   /data1/bfernando/conda_envs/scintegrate/bin/Rscript 01_root_rna_call_nuclei.R

library(Seurat)        # Read10X() reads Cell Ranger output
library(DropletUtils)  # barcodeRanks() finds the knee of the curve
library(ggplot2)       # plots


# ---------- settings ----------

# Cell Ranger output folder of each replicate (our remapping onto Wm82.a6)
rep3_folder <- "/data2/bfernando/ATAC_Seq/snRNA/Root/rep3/Root_snRNA_rep3_cellranger/outs"
rep4_folder <- "/data2/bfernando/ATAC_Seq/snRNA/Root/rep4/Root_snRNA_rep4_cellranger/outs"

# where the plots and tables go
output_folder <- "/data2/bfernando/ATAC_Seq/snRNA_analysis/01_call_nuclei"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

# UMI cutoffs we want to compare
cutoffs_to_test <- c(200, 300, 500, 750, 1000)


# ---------- function: look at one replicate ----------

look_at_replicate <- function(rep_name, cellranger_folder) {

  print(paste("=====", rep_name, "====="))

  # 1. Load every barcode. Rows = genes, columns = barcodes.
  raw_counts <- Read10X(file.path(cellranger_folder, "raw_feature_bc_matrix"))

  # 2. Total UMIs in each barcode. Remove barcodes with zero UMIs.
  umis_per_barcode <- colSums(raw_counts)
  has_umis <- umis_per_barcode > 0
  raw_counts <- raw_counts[, has_umis]
  umis_per_barcode <- umis_per_barcode[has_umis]

  # Genes detected in each barcode (genes with at least 1 UMI)
  genes_per_barcode <- colSums(raw_counts > 0)

  print(paste("Barcodes with at least 1 UMI:", length(umis_per_barcode)))

  # Cell Ranger's own list of nuclei, to compare with
  cellranger_nuclei <- colnames(Read10X(file.path(cellranger_folder, "filtered_feature_bc_matrix")))
  cellranger_cutoff <- min(umis_per_barcode[cellranger_nuclei])
  print(paste("Cell Ranger called", length(cellranger_nuclei), "nuclei"))
  print(paste("Lowest UMI count among Cell Ranger nuclei:", cellranger_cutoff))

  # 3. Knee and inflection of the barcode-rank curve
  ranks <- barcodeRanks(raw_counts)
  knee <- metadata(ranks)$knee
  inflection <- metadata(ranks)$inflection
  print(paste("Knee:", knee, "UMIs"))
  print(paste("Inflection:", round(inflection), "UMIs"))

  # 4. Table: how many barcodes pass each cutoff
  all_cutoffs <- c(cutoffs_to_test, round(inflection), knee, cellranger_cutoff)
  cutoff_names <- c(rep("fixed", length(cutoffs_to_test)), "inflection", "knee", "Cell Ranger")

  barcodes_passing <- c()
  for (cutoff in all_cutoffs) {
    n <- sum(umis_per_barcode >= cutoff)
    barcodes_passing <- c(barcodes_passing, n)
  }

  cutoff_table <- data.frame(
    cutoff_type = cutoff_names,
    min_UMIs = all_cutoffs,
    barcodes_passing = barcodes_passing
  )
  print(cutoff_table)
  write.csv(cutoff_table, file.path(output_folder, paste0(rep_name, "_cutoff_table.csv")), row.names = FALSE)

  # 5a. Barcode-rank plot.
  #     Barcodes sorted from most to fewest UMIs, both axes on log scale.
  #     Real nuclei = the high plateau on the left; the steep drop = where nuclei end.
  rank_data <- data.frame(
    rank = ranks$rank,
    total_umis = ranks$total
  )

  rank_plot <- ggplot(rank_data, aes(x = rank, y = total_umis)) +
    geom_point(size = 0.3) +
    scale_x_log10(labels = scales::comma) +   # show 1,000 instead of 1e+03
    scale_y_log10(labels = scales::comma) +
    geom_hline(yintercept = knee, colour = "blue", linetype = "dashed") +
    geom_hline(yintercept = inflection, colour = "darkgreen", linetype = "dashed") +
    geom_hline(yintercept = cellranger_cutoff, colour = "red", linetype = "dashed") +
    labs(
      title = paste("Root snRNA", rep_name, "- barcode rank plot"),
      subtitle = "blue = knee, green = inflection, red = Cell Ranger cutoff",
      x = "barcode rank",
      y = "UMIs per barcode"
    ) +
    theme_bw()
  ggsave(file.path(output_folder, paste0(rep_name, "_barcode_rank.png")), rank_plot, width = 7, height = 5)

  # 5b. Genes vs UMIs, for barcodes with at least 200 UMIs.
  #     Real nuclei form a tight diagonal cloud. Red = called by Cell Ranger.
  scatter_data <- data.frame(
    umis = umis_per_barcode,
    genes = genes_per_barcode,
    called_by_cellranger = names(umis_per_barcode) %in% cellranger_nuclei
  )
  scatter_data <- scatter_data[scatter_data$umis >= 200, ]

  scatter_plot <- ggplot(scatter_data, aes(x = umis, y = genes, colour = called_by_cellranger)) +
    geom_point(size = 0.3, alpha = 0.5) +
    scale_x_log10(labels = scales::comma) +   # show 1,000 instead of 1e+03
    scale_y_log10(labels = scales::comma) +
    scale_colour_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
    labs(
      title = paste("Root snRNA", rep_name, "- genes vs UMIs"),
      x = "UMIs per barcode",
      y = "genes per barcode",
      colour = "Cell Ranger nucleus"
    ) +
    theme_bw()
  ggsave(file.path(output_folder, paste0(rep_name, "_genes_vs_umis.png")), scatter_plot, width = 7, height = 5)
}


# ---------- run it on both replicates ----------

look_at_replicate("rep3", rep3_folder)
look_at_replicate("rep4", rep4_folder)

print(paste("Plots and tables saved in:", output_folder))
