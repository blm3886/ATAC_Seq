# 04_export_cluster_json.R
#
# Write two simple JSON files: which cluster each nucleus of ATAC and snRNA belongs to.
#
#   rna_nucleus_clusters.json   every snRNA nucleus -> its RNA cluster (Seurat, Louvain)
#   atac_nucleus_clusters.json  every scATAC nucleus -> the RNA cluster it was matched to
#                               (label transfer, from 02_atac_rna_correlation.R)
#
# Both use the same cluster numbers (the RNA clusters), so they can be compared directly.
# Format: { "rep3_AAACCCAAGCCTCACG-1": 0, "rep3_AAACCCAAGCGGGTAT-1": 0, ... }
#
# Inputs (already made by earlier scripts):
#   snRNA_analysis/03_clusters/<Tissue>/nuclei_table.csv
#   integration/<Tissue>/atac_predicted_rna_clusters.csv
#
# usage:  Rscript 04_export_cluster_json.R <Tissue>
#   e.g.  /data1/bfernando/conda_envs/scintegrate/bin/Rscript integration/04_export_cluster_json.R Root

library(jsonlite)


# ---------- settings ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]

project_folder <- "/data2/bfernando/ATAC_Seq"
rna_table_file  <- file.path(project_folder, "snRNA_analysis", "03_clusters", tissue, "nuclei_table.csv")
atac_table_file <- file.path(project_folder, "integration", tissue, "atac_predicted_rna_clusters.csv")
output_folder   <- file.path(project_folder, "integration", tissue)

only_confident_atac <- FALSE   # TRUE = keep only ATAC nuclei with prediction score >= 0.5


# ---------- RNA: nucleus -> cluster ----------

rna <- read.csv(rna_table_file)
rna_clusters <- as.list(as.integer(rna$cluster))
names(rna_clusters) <- rna$nucleus

write_json(rna_clusters, file.path(output_folder, "rna_nucleus_clusters.json"),
           auto_unbox = TRUE, pretty = TRUE)
print(paste("RNA:", length(rna_clusters), "nuclei written"))


# ---------- ATAC: nucleus -> matched RNA cluster ----------

atac <- read.csv(atac_table_file)
if (only_confident_atac) {
  atac <- atac[atac$confident, ]
}
atac_clusters <- as.list(as.integer(atac$predicted_rna_cluster))
names(atac_clusters) <- atac$nucleus

write_json(atac_clusters, file.path(output_folder, "atac_nucleus_clusters.json"),
           auto_unbox = TRUE, pretty = TRUE)
print(paste("ATAC:", length(atac_clusters), "nuclei written"))

print("Done.")
