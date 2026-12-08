# 05_archr_gene_scores.R
#
# ArchR gene scores + a new RNA-cluster assignment for every scATAC nucleus.
#
# Gene score (ArchR) = how open a gene is in one nucleus, counting Tn5 cuts
#   - over the gene body, and up to 100 kb around it,
#   - each cut weighted by distance: close cuts count a lot, far cuts count little,
#   - stopping at the neighbouring genes (cuts are not shared with the next gene).
#   Similar to the Script 03 showed this "distance-weighted" idea matches expression best.
#
# New cluster assignment (ArchR addGeneIntegrationMatrix = Seurat CCA label transfer,
# but using the ArchR gene scores instead of our simple gene-body counts).
# Same fair-test rule as script 02: only the "anchor" variable genes are used,
# the held-out test genes are kept out so they can be used for the correlation later.
#
# Needs:  Cell Ranger fragments.tsv.gz of every replicate
#         scATAC/<Tissue>/merged/nuclei_table.csv                 (which nuclei to keep)
#         snRNA_analysis/03_clusters/<Tissue>/objects/3_clustered.rds
#         integration/<Tissue>/gene_correlations_atac_vs_rna.csv   (held-out test genes, script 02)
#         integration/<Tissue>/atac_predicted_rna_clusters.csv     (old assignment, to compare)
#
# Output: integration/<Tissue>/archr/
#           gene_scores_archr.rds                  genes x nuclei (sparse), nuclei named "rep_barcode"
#           atac_predicted_rna_clusters_archr.csv  new assignment + score + old assignment
#           atac_nucleus_clusters_archr.json       {"rep3_AAAC...-1": 0, ...}
#           gene_scores_per_cluster.csv / .json    average gene score per predicted RNA cluster
#           old_vs_new_assignment.png, prediction_scores_old_vs_new.png
#         The ArchR project itself (Arrow files, big) goes to /data1/bfernando/ATAC_Seq_results/archr/<Tissue>
#
# usage:  Rscript 05_archr_gene_scores.R <Tissue>
#   e.g.  /data1/bfernando/conda_envs/archr/bin/Rscript integration/05_archr_gene_scores.R Root

suppressPackageStartupMessages({
  library(ArchR)
  library(Seurat)
  library(rtracklayer)
  library(Matrix)
  library(ggplot2)
  library(jsonlite)
})


# ---------- settings ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]

project_folder <- "/data2/bfernando/ATAC_Seq"
output_folder  <- file.path(project_folder, "integration", tissue, "archr")
archr_folder   <- file.path("/data1/bfernando/ATAC_Seq_results/archr", tissue)   # big files
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(archr_folder,  recursive = TRUE, showWarnings = FALSE)

gtf_file   <- file.path(project_folder, "reference", "Gmax_Wm82a6.phytozome.gtf")
fai_file   <- file.path(project_folder, "reference", "Gmax_Wm82a6.fasta.fai")
rna_folder <- file.path(project_folder, "snRNA_analysis", "03_clusters", tissue)

min_prediction_score <- 0.5   # same "confident" cut-off as script 02
number_of_threads    <- 6

addArchRThreads(threads = number_of_threads)
addArchRChrPrefix(chrPrefix = FALSE)   # our chromosomes are "Chr01", not "chr1"
set.seed(1)

# ArchR writes its files relative to the working folder
setwd(archr_folder)


# ---------- 1. genome + gene annotation for soybean (Wm82.a6, Phytozome) ----------

# chromosome sizes (Chr01-Chr20) from the FASTA index
fai <- read.delim(fai_file, header = FALSE)
fai <- fai[grepl("^Chr[0-9]+$", fai$V1), ]
chromosome_sizes <- GRanges(fai$V1, IRanges(1, fai$V2))

# ArchR normally builds this from a BSgenome package; soybean has none, so we build it by hand.
# No blacklist exists for soybean, so the blacklist is empty.
# genome = "nullGenome" tells ArchR there is no BSgenome (only motif/peak functions need one).
genome_annotation <- SimpleList(genome     = "nullGenome",
                                chromSizes = chromosome_sizes,
                                blacklist  = GRanges())

# genes, exons and TSSs from the Phytozome GTF; "symbol" = gene ID, same names as the snRNA data
gtf <- import(gtf_file)
gtf <- gtf[seqnames(gtf) %in% fai$V1]

exons <- gtf[gtf$type == "exon"]
exons$symbol <- exons$gene_id

genes <- unlist(range(split(exons, exons$gene_id)))   # gene = first to last exon
genes$symbol <- names(genes)
names(genes) <- NULL

gene_annotation <- createGeneAnnotation(genes = genes,
                                        exons = exons[, "symbol"],
                                        TSS   = resize(genes, width = 1, fix = "start"))
print(paste("Genes in annotation:", length(genes)))


# ---------- 2. which nuclei to keep: the ones in our merged Socrates dataset ----------

nuclei_table <- read.csv(file.path(project_folder, "scATAC", tissue, "merged", "nuclei_table.csv"))
print(paste("Nuclei in merged ATAC:", nrow(nuclei_table)))

samples  <- read.delim(file.path(project_folder, "samples.tsv"))
rep_list <- samples$rep[samples$assay == "scATAC" & samples$tissue == tissue]

fragment_files <- c()
valid_barcodes <- list()
for (rep in rep_list) {
  fragment_files[rep] <- file.path(project_folder, "scATAC", tissue, rep,
                                   paste0(tissue, "_", rep, "_cellranger"), "outs", "fragments.tsv.gz")
  valid_barcodes[[rep]] <- nuclei_table$original_barcode[nuclei_table$rep == rep]
}


# ---------- 3. Arrow files: fragments -> tile matrix + gene score matrix ----------
# QC cut-offs are set very low because the nuclei were already chosen by Socrates.

arrow_files <- createArrowFiles(inputFiles       = fragment_files,
                                sampleNames      = names(fragment_files),
                                validBarcodes    = valid_barcodes,
                                geneAnnotation   = gene_annotation,
                                genomeAnnotation = genome_annotation,
                                minTSS           = 0,
                                minFrags         = 100,
                                maxFrags         = 1e7,
                                excludeChr       = c("ChrC", "ChrM"),
                                addTileMat       = TRUE,
                                addGeneScoreMat  = TRUE)

archr_project <- ArchRProject(ArrowFiles       = arrow_files,
                              outputDirectory  = "ArchR_project",
                              geneAnnotation   = gene_annotation,
                              genomeAnnotation = genome_annotation,
                              copyArrows       = FALSE)
print(paste("Nuclei in ArchR project:", nCells(archr_project)))


# ---------- 4. ATAC embedding: iterative LSI on the tiles, then Harmony across replicates ----------

archr_project <- addIterativeLSI(archr_project, useMatrix = "TileMatrix", name = "IterativeLSI")
archr_project <- addHarmony(archr_project, reducedDims = "IterativeLSI", name = "Harmony", groupBy = "Sample")


# ---------- 5. new RNA-cluster assignment, with the same anchor genes as script 02 ----------

rna <- readRDS(file.path(rna_folder, "objects", "3_clustered.rds"))
rna[["RNA"]] <- as(rna[["RNA"]], "Assay")            # ArchR reads the older Seurat assay format
rna$rna_cluster <- as.character(rna$seurat_clusters)

# held-out test genes from script 02 must NOT be used for the assignment
old_correlations <- read.csv(file.path(project_folder, "integration", tissue, "gene_correlations_atac_vs_rna.csv"))
test_genes   <- old_correlations$gene[old_correlations$group == "variable genes (held out)"]
score_genes  <- getFeatures(archr_project, useMatrix = "GeneScoreMatrix")
anchor_genes <- setdiff(intersect(VariableFeatures(rna), score_genes), test_genes)
print(paste("Anchor genes:", length(anchor_genes), "| held-out test genes:", length(test_genes)))

archr_project <- addGeneIntegrationMatrix(ArchRProj   = archr_project,
                                          useMatrix   = "GeneScoreMatrix",
                                          reducedDims = "Harmony",
                                          seRNA       = rna,
                                          groupRNA    = "rna_cluster",
                                          genesUse    = anchor_genes,
                                          addToArrow  = FALSE,
                                          nameCell    = "predictedCell",
                                          nameGroup   = "predictedGroup",
                                          nameScore   = "predictedScore",
                                          force       = TRUE)

saveArchRProject(archr_project, load = FALSE)


# ---------- 6. table: new vs old assignment for every nucleus ----------

# ArchR names nuclei "rep3#AAAC...-1"; we use "rep3_AAAC...-1"
cell_data <- as.data.frame(getCellColData(archr_project))
new_table <- data.frame(nucleus          = sub("#", "_", rownames(cell_data)),
                        rep              = cell_data$Sample,
                        archr_rna_cluster = cell_data$predictedGroup,
                        archr_score       = cell_data$predictedScore)
new_table$archr_confident <- new_table$archr_score >= min_prediction_score

old_table <- read.csv(file.path(project_folder, "integration", tissue, "atac_predicted_rna_clusters.csv"))
comparison <- merge(new_table,
                    old_table[, c("nucleus", "predicted_rna_cluster", "prediction_score", "confident")],
                    by = "nucleus", all.x = TRUE)
names(comparison)[names(comparison) == "predicted_rna_cluster"] <- "old_rna_cluster"
names(comparison)[names(comparison) == "prediction_score"]      <- "old_score"
names(comparison)[names(comparison) == "confident"]             <- "old_confident"
comparison$same_cluster <- as.character(comparison$archr_rna_cluster) == as.character(comparison$old_rna_cluster)

write.csv(comparison, file.path(output_folder, "atac_predicted_rna_clusters_archr.csv"), row.names = FALSE)

print(paste("Confident nuclei, old (gene body + 500 bp):", sum(comparison$old_confident, na.rm = TRUE),
            "| new (ArchR):", sum(comparison$archr_confident), "of", nrow(comparison)))
print(paste("Nuclei given the same RNA cluster by both:", sum(comparison$same_cluster, na.rm = TRUE)))

# JSON: nucleus -> RNA cluster number (same format as script 04)
cluster_list <- as.list(as.integer(comparison$archr_rna_cluster))
names(cluster_list) <- comparison$nucleus
write_json(cluster_list, file.path(output_folder, "atac_nucleus_clusters_archr.json"), auto_unbox = TRUE)


# ---------- 7. plots: old vs new ----------

# heatmap: rows = old cluster, columns = new cluster, colour = fraction of the old cluster's nuclei
counts <- as.data.frame(table(old = comparison$old_rna_cluster, new = comparison$archr_rna_cluster))
counts$fraction_of_old <- counts$Freq / ave(counts$Freq, counts$old, FUN = sum)

heatmap_plot <- ggplot(counts, aes(x = new, y = old, fill = fraction_of_old)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "darkred", name = "fraction of\nold cluster") +
  labs(title = paste(tissue, "- RNA cluster given to each ATAC nucleus"),
       x = "new assignment (ArchR gene scores)", y = "old assignment (script 02)") +
  theme_bw()
ggsave(file.path(output_folder, "old_vs_new_assignment.png"), heatmap_plot, width = 9, height = 8)

score_table <- rbind(data.frame(method = "old (gene body + 500 bp)", score = comparison$old_score),
                     data.frame(method = "new (ArchR gene scores)",  score = comparison$archr_score))
score_plot <- ggplot(score_table, aes(x = score, fill = method)) +
  geom_histogram(bins = 50, alpha = 0.6, position = "identity") +
  geom_vline(xintercept = min_prediction_score, linetype = "dashed") +
  labs(title = paste(tissue, "- how confident is each assignment?"),
       x = "prediction score (1 = very sure)", y = "number of nuclei") +
  theme_bw()
ggsave(file.path(output_folder, "prediction_scores_old_vs_new.png"), score_plot, width = 9, height = 5)


# ---------- 8. gene scores: per nucleus (.rds) and per predicted RNA cluster (.csv / .json) ----------

gene_score_se <- getMatrixFromProject(archr_project, useMatrix = "GeneScoreMatrix")
gene_scores <- assay(gene_score_se, "GeneScoreMatrix")
rownames(gene_scores) <- rowData(gene_score_se)$name
colnames(gene_scores) <- sub("#", "_", colnames(gene_scores))
saveRDS(gene_scores, file.path(output_folder, "gene_scores_archr.rds"))

# average gene score per predicted RNA cluster (confident nuclei only)
confident_nuclei <- comparison$nucleus[comparison$archr_confident]
cluster_of_nucleus <- setNames(comparison$archr_rna_cluster, comparison$nucleus)[confident_nuclei]
cluster_design <- sparse.model.matrix(~ 0 + factor(cluster_of_nucleus))
colnames(cluster_design) <- levels(factor(cluster_of_nucleus))
cluster_sums <- gene_scores[, confident_nuclei] %*% cluster_design
gene_scores_per_cluster <- as.matrix(t(t(cluster_sums) / colSums(cluster_design)))

write.csv(gene_scores_per_cluster, file.path(output_folder, "gene_scores_per_cluster.csv"))
write_json(as.data.frame(gene_scores_per_cluster), file.path(output_folder, "gene_scores_per_cluster.json"),
           dataframe = "rows", rownames = "gene", digits = 4)

print(paste("Done. Outputs in", output_folder))
