# 04_cluster.R
#
# Socrates step 3: cluster the nuclei and draw UMAPs.
#   - Louvain clustering on the SVD components
#   - UMAP coloured by cluster, by sequencing depth, and by TSS fraction
#     (the last two check that no cluster is just "low-quality nuclei")
#
# usage:  Rscript 04_cluster.R <Tissue> <rep>
#   e.g.  /data1/bfernando/conda_envs/socrates/bin/Rscript 04_cluster.R Root rep2

library(Socrates)
library(ggplot2)


# ---------- inputs ----------

inputs <- commandArgs(trailingOnly = TRUE)
tissue <- inputs[1]
rep    <- inputs[2]
name   <- paste0(tissue, "_", rep)

work_folder <- file.path("/data2/bfernando/ATAC_Seq/scATAC", tissue, rep, "socrates")
setwd(work_folder)

soc <- readRDS(paste0(name, ".socrates_clean.rds"))
print(paste("Nuclei:", nrow(soc$meta)))


# ---------- 1. clustering ----------
# res = resolution: higher gives more, smaller clusters (0.4 = Socrates default)

soc <- callClusters(soc, res = 0.4, verbose = TRUE)

clusters <- soc$Clusters     # one row per nucleus, with umap1, umap2 and LouvainClusters
print(paste("Number of clusters:", length(unique(clusters$LouvainClusters))))
print(table(clusters$LouvainClusters))


# ---------- 2. UMAP coloured by cluster ----------

cluster_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = factor(LouvainClusters))) +
  geom_point(size = 0.3) +
  labs(title = paste(name, "scATAC (Wm82.a6) - clusters"), colour = "cluster") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme_classic()

ggsave(paste0(name, "_UMAP_clusters.pdf"), cluster_plot, width = 7, height = 6)


# ---------- 3. UMAP coloured by quality ----------

clusters$log10_tn5_cuts <- log10(clusters$total)
clusters$tss_fraction   <- clusters$tss / clusters$total

depth_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = log10_tn5_cuts)) +
  geom_point(size = 0.3) +
  scale_colour_viridis_c() +
  labs(title = paste(name, "- log10 Tn5 cuts per nucleus")) +
  theme_classic()

tss_plot <- ggplot(clusters, aes(x = umap1, y = umap2, colour = tss_fraction)) +
  geom_point(size = 0.3) +
  scale_colour_viridis_c() +
  labs(title = paste(name, "- fraction of cuts near TSS")) +
  theme_classic()

ggsave(paste0(name, "_UMAP_depth.pdf"), depth_plot, width = 7, height = 6)
ggsave(paste0(name, "_UMAP_tss.pdf"),   tss_plot,   width = 7, height = 6)


# ---------- 4. save ----------

parts_to_save <- c("counts", "meta", "residuals", "PCA", "UMAP", "Clusters", "norm_method", "rdMethod")
parts_to_save <- intersect(parts_to_save, names(soc))

saveRDS(soc[parts_to_save], paste0(name, ".socrates_clustered.rds"))
write.table(clusters, paste0(name, ".clusters.tsv"), sep = "\t", quote = FALSE)
print("Done.")
