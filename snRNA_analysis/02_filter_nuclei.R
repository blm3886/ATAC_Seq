# 02_filter_nuclei.R
#
# Goal: keep the barcodes whose UMI count is between a lower and an upper cutoff,
#       and save them as a Seurat object we can use for the rest of the analysis.
#
#   lower cutoff -> removes empty droplets / debris (too little RNA)
#   upper cutoff -> removes likely doublets (two nuclei in one droplet = too much RNA)
#
# How to run (one replicate at a time):
#   Rscript 02_filter_nuclei.R <rep_name> <cellranger_outs_folder> <min_UMIs> <max_UMIs>
#
# Example:
#   /data1/bfernando/conda_envs/scintegrate/bin/Rscript 02_filter_nuclei.R \
#       rep3 /data2/bfernando/ATAC_Seq/snRNA/Root/rep3/Root_snRNA_rep3_cellranger/outs 1000 20000
#
# Output (in snRNA_analysis/02_filtered/):
#   <rep_name>_nuclei.rds            Seurat object with the kept nuclei (input for the next script)
#   <rep_name>_filter_summary.csv    how many barcodes were kept / removed
#   <rep_name>_kept_range.png        barcode-rank plot with the two cutoffs drawn on it

library(Seurat)
library(ggplot2)


# ---------- read the 4 inputs from the command line ----------

inputs <- commandArgs(trailingOnly = TRUE)

if (length(inputs) != 4) {
  stop("Need 4 inputs: <rep_name> <cellranger_outs_folder> <min_UMIs> <max_UMIs>")
}

rep_name          <- inputs[1]
cellranger_folder <- inputs[2]
min_umis          <- as.numeric(inputs[3])
max_umis          <- as.numeric(inputs[4])

if (is.na(min_umis) || is.na(max_umis) || min_umis >= max_umis) {
  stop("min_UMIs and max_UMIs must be numbers, and min must be smaller than max")
}

output_folder <- "/data2/bfernando/ATAC_Seq/snRNA_analysis/02_filtered"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

print(paste("Replicate:", rep_name))
print(paste("Keeping barcodes with", min_umis, "to", max_umis, "UMIs"))


# ---------- 1. load all barcodes ----------

raw_counts <- Read10X(file.path(cellranger_folder, "raw_feature_bc_matrix"))
umis_per_barcode <- colSums(raw_counts)

# Cell Ranger's own nuclei, so we can compare later
cellranger_nuclei <- colnames(Read10X(file.path(cellranger_folder, "filtered_feature_bc_matrix")))


# ---------- 2. keep barcodes between the two cutoffs ----------

above_min <- umis_per_barcode >= min_umis
below_max <- umis_per_barcode <= max_umis
keep      <- above_min & below_max

kept_counts <- raw_counts[, keep]

n_with_umis   <- sum(umis_per_barcode > 0)
n_too_low     <- sum(umis_per_barcode > 0 & !above_min)
n_too_high    <- sum(!below_max)
n_kept        <- sum(keep)
n_kept_and_cr <- sum(colnames(kept_counts) %in% cellranger_nuclei)

summary_table <- data.frame(
  step = c(
    "barcodes with at least 1 UMI",
    paste("removed: fewer than", min_umis, "UMIs"),
    paste("removed: more than", max_umis, "UMIs"),
    "KEPT",
    "kept AND called by Cell Ranger",
    "Cell Ranger called in total"
  ),
  barcodes = c(n_with_umis, n_too_low, n_too_high, n_kept, n_kept_and_cr, length(cellranger_nuclei))
)
print(summary_table)
write.csv(summary_table, file.path(output_folder, paste0(rep_name, "_filter_summary.csv")), row.names = FALSE)


# ---------- 3. make the Seurat object ----------

nuclei <- CreateSeuratObject(counts = kept_counts, project = rep_name)

# extra information for each nucleus
nuclei$replicate            <- rep_name
nuclei$original_barcode     <- colnames(nuclei)                      # needed to match the paper's barcodes
nuclei$called_by_cellranger <- colnames(nuclei) %in% cellranger_nuclei

# put the replicate name in front of each barcode (e.g. rep3_AAACCC...-1),
# so barcodes from rep3 and rep4 never clash when we merge them later
nuclei <- RenameCells(nuclei, add.cell.id = rep_name)

saveRDS(nuclei, file.path(output_folder, paste0(rep_name, "_nuclei.rds")))
print(paste("Saved", ncol(nuclei), "nuclei to", file.path(output_folder, paste0(rep_name, "_nuclei.rds"))))


# ---------- 4. plot: which part of the curve did we keep? ----------

sorted_umis <- sort(umis_per_barcode[umis_per_barcode > 0], decreasing = TRUE)

rank_data <- data.frame(
  rank       = seq_along(sorted_umis),
  total_umis = sorted_umis,
  kept       = sorted_umis >= min_umis & sorted_umis <= max_umis
)

rank_plot <- ggplot(rank_data, aes(x = rank, y = total_umis, colour = kept)) +
  geom_point(size = 0.3) +
  scale_x_log10(labels = scales::comma) +
  scale_y_log10(labels = scales::comma) +
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "red")) +
  geom_hline(yintercept = min_umis, linetype = "dashed") +
  geom_hline(yintercept = max_umis, linetype = "dashed") +
  labs(
    title    = paste("Root snRNA", rep_name, "- kept barcodes in red"),
    subtitle = paste("kept", n_kept, "barcodes with", min_umis, "to", max_umis, "UMIs"),
    x        = "barcode rank",
    y        = "UMIs per barcode",
    colour   = "kept"
  ) +
  theme_bw()

ggsave(file.path(output_folder, paste0(rep_name, "_kept_range.png")), rank_plot, width = 7, height = 5)
print("Done.")
