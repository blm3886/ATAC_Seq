# check_root_atac_barcodes.R
#
# Question: are the root scATAC nuclei in the paper the same nuclei as in the SRA reads we remapped?
#
# The paper's ATAC barcodes look like  AAACGAAAGACCATAA-<library name>
#   (their fixBC.pl script replaced Cell Ranger's "-1" with the library name)
# Our Cell Ranger ATAC barcodes look like  AAACGAAAGACCATAA-1
# We remove both endings and compare the 16-letter barcodes.
#
# Same library  -> most of the paper's nuclei are also nuclei in our data (thousands shared)
# Different     -> only a handful shared (chance level), like we saw for snRNA
#
# Before running, download + unzip the paper's root gene-accessibility matrix (678 MB):
#   cd /data1/bfernando/ATAC_Seq_work/paper_GEO
#   wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270392/suppl/GSE270392_Gm_atlas_Root_metav3_gene_sparse.rds.gz
#   gunzip GSE270392_Gm_atlas_Root_metav3_gene_sparse.rds.gz
#
# How to run:
#   /data1/bfernando/conda_envs/scintegrate/bin/Rscript check_root_atac_barcodes.R

library(Matrix)


# ---------- settings ----------

paper_file <- "/data1/bfernando/ATAC_Seq_work/paper_GEO/GSE270392_Gm_atlas_Root_metav3_gene_sparse.rds"

# our Cell Ranger ATAC output for the 5 root replicates
our_root_folder <- "/data2/bfernando/ATAC_Seq/scATAC/Root"
replicates <- c("rep1", "rep2", "rep3", "rep4", "rep5")


# ---------- 1. the paper's root ATAC nuclei ----------

paper_matrix <- readRDS(paper_file)

# cells are usually the columns; if the column names look like gene IDs, the cells are the rows instead
paper_cells <- colnames(paper_matrix)
if (grepl("Glyma", paper_cells[1])) {
  paper_cells <- rownames(paper_matrix)
}

print(paste("Paper root ATAC nuclei:", length(paper_cells)))
print("Example paper cell names:")
print(head(paper_cells, 3))

# split "BARCODE-library" into the barcode and the library name
paper_barcode <- sub("-.*$", "", paper_cells)       # everything before the first "-"
paper_library <- sub("^[ACGTN]+-", "", paper_cells)  # everything after it

print("Paper nuclei per library:")
print(table(paper_library))


# ---------- 2. compare with each of our replicates ----------

results <- data.frame()

for (rep in replicates) {

  # Cell Ranger's per-barcode table; is__cell_barcode = 1 means Cell Ranger called it a nucleus
  singlecell_file <- file.path(our_root_folder, rep, paste0("Root_", rep, "_cellranger"), "outs", "singlecell.csv")
  singlecell <- read.csv(singlecell_file)

  our_cells <- singlecell$barcode[singlecell$is__cell_barcode == 1]
  our_cells <- sub("-1$", "", our_cells)               # remove the "-1"

  # how many of each paper library's nuclei are also nuclei in this replicate?
  for (lib in unique(paper_library)) {
    paper_bc_this_lib <- paper_barcode[paper_library == lib]
    shared <- sum(paper_bc_this_lib %in% our_cells)

    results <- rbind(results, data.frame(
      our_replicate   = rep,
      our_nuclei      = length(our_cells),
      paper_library   = lib,
      paper_nuclei    = length(paper_bc_this_lib),
      shared_barcodes = shared
    ))
  }
}

print(results)
write.csv(results, "root_atac_barcode_check.csv", row.names = FALSE)
print("Saved: root_atac_barcode_check.csv")
