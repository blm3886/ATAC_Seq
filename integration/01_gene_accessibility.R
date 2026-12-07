# 01_gene_accessibility.R
#
# Gene accessibility: for every scATAC nucleus, how open is each gene?
# = number of Tn5 cuts (fragments) falling in the gene body + 500 bp upstream.
#
# This turns ATAC data into a genes x nuclei table, just like the snRNA counts,
# so the two can be compared gene by gene.
#
# Input:  Cell Ranger fragments.tsv.gz of every replicate
#         + the nuclei that passed Socrates QC (<Tissue>_<rep>.clean_cells_meta.tsv)
# Output: /data2/bfernando/ATAC_Seq/integration/<Tissue>/gene_accessibility.rds
#         (sparse matrix, genes x nuclei; nuclei named "<rep>_<barcode>" like the merged ATAC object)
#
# usage:  Rscript 01_gene_accessibility.R <Tissue>
#   e.g.  /data1/bfernando/conda_envs/scintegrate/bin/Rscript integration/01_gene_accessibility.R Root

library(Signac)
library(GenomicRanges)
library(rtracklayer)
library(Matrix)


# ---------- settings ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]

project_folder <- "/data2/bfernando/ATAC_Seq"
gene_file      <- file.path(project_folder, "reference", "Wm82a6_phytozome.Chr.gene.gff3")
output_folder  <- file.path(project_folder, "integration", tissue)
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

upstream_bp <- 500    # how far upstream of the gene start to include (promoter region)


# ---------- 1. gene regions ----------

genes <- import(gene_file)
genes <- genes[genes$type == "gene"]
names(genes) <- genes$Name                      # e.g. Glyma.01G000100 (same IDs as the snRNA data)

# add 500 bp on the upstream side (Extend knows which side is upstream from the strand)
gene_regions <- Extend(genes, upstream = upstream_bp, downstream = 0)
gene_regions <- granges(gene_regions)           # keep only coordinates (this drops the names...)
names(gene_regions) <- genes$Name               # ...so put the gene IDs back
print(paste("Genes:", length(gene_regions)))


# ---------- 2. count cuts per gene, one replicate at a time ----------

samples  <- read.delim(file.path(project_folder, "samples.tsv"))
rep_list <- samples$rep[samples$assay == "scATAC" & samples$tissue == tissue]

matrix_per_rep <- list()

for (rep in rep_list) {

  rep_folder     <- file.path(project_folder, "scATAC", tissue, rep)
  fragments_file <- file.path(rep_folder, paste0(tissue, "_", rep, "_cellranger"), "outs", "fragments.tsv.gz")
  nuclei_file    <- file.path(rep_folder, "socrates", paste0(tissue, "_", rep, ".clean_cells_meta.tsv"))

  # nuclei that passed QC in this replicate
  nuclei   <- read.delim(nuclei_file)
  barcodes <- nuclei$cellID                      # as in the fragments file, e.g. "AAAC...-1"
  print(paste(rep, ":", length(barcodes), "nuclei"))

  # count fragments in each gene region for each nucleus
  fragments <- CreateFragmentObject(path = fragments_file, cells = barcodes, validate.fragments = FALSE)
  counts <- FeatureMatrix(fragments = fragments, features = gene_regions, cells = barcodes)

  # FeatureMatrix names rows "Chr01-78503-104094"; put the gene IDs back
  region_names   <- paste(seqnames(gene_regions), start(gene_regions), end(gene_regions), sep = "-")
  rownames(counts) <- names(gene_regions)[match(rownames(counts), region_names)]

  # same nucleus names as the merged ATAC object: "<rep>_<barcode>"
  colnames(counts) <- paste0(rep, "_", colnames(counts))

  matrix_per_rep[[rep]] <- counts
}


# ---------- 3. combine replicates and save ----------

# make sure every replicate has the same genes in the same order
all_genes <- names(gene_regions)
for (rep in rep_list) {
  m <- matrix_per_rep[[rep]]
  missing_genes <- setdiff(all_genes, rownames(m))
  if (length(missing_genes) > 0) {
    empty <- Matrix(0, nrow = length(missing_genes), ncol = ncol(m), sparse = TRUE,
                    dimnames = list(missing_genes, colnames(m)))
    m <- rbind(m, empty)
  }
  matrix_per_rep[[rep]] <- m[all_genes, ]
}

gene_accessibility <- do.call(cbind, matrix_per_rep)
print(paste("Gene accessibility matrix:", nrow(gene_accessibility), "genes x",
            ncol(gene_accessibility), "nuclei"))

saveRDS(gene_accessibility, file.path(output_folder, "gene_accessibility.rds"))

# small summary: how many cuts land in genes per nucleus
cuts_in_genes <- data.frame(nucleus     = colnames(gene_accessibility),
                            rep         = sub("_.*", "", colnames(gene_accessibility)),
                            cuts_in_genes = Matrix::colSums(gene_accessibility),
                            genes_open  = Matrix::colSums(gene_accessibility > 0))
write.csv(cuts_in_genes, file.path(output_folder, "gene_accessibility_per_nucleus.csv"), row.names = FALSE)

print("Done.")
