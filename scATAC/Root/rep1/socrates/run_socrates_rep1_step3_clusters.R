# Root rep1, Socrates part 3: cluster cells and plot the UMAP
library(Socrates)
library(ggplot2)

soc <- readRDS("Root_rep1.socrates_clean.rds")
cat("cells:", nrow(soc$meta), "\n")

# ---- 1. cluster: graph-based (Louvain) clustering on the SVD components ----
# res = resolution: higher -> more, smaller clusters (0.4 is Socrates' default)
soc <- callClusters(soc, res = 0.4, verbose = TRUE)

# callClusters puts the result in soc$Clusters (one row per cell, column "LouvainClusters")
cl <- soc$Clusters
cat("number of clusters:", length(unique(cl$LouvainClusters)), "\n")
print(table(cl$LouvainClusters))

# ---- 2. plot the UMAP coloured by cluster ----
p1 <- ggplot(cl, aes(umap1, umap2, colour = factor(LouvainClusters))) +
      geom_point(size = 0.3) +
      labs(colour = "cluster", title = "Root rep1 scATAC (Wm82.a6) - clusters") +
      theme_classic() + guides(colour = guide_legend(override.aes = list(size = 3)))
ggsave("Root_rep1_UMAP_clusters.pdf", p1, width = 7, height = 6)

# ---- 3. same UMAP coloured by quality (check no cluster is just "low-quality cells") ----
cl$log10_tn5 <- log10(cl$total)
cl$tss_frac  <- cl$tss / cl$total
p2 <- ggplot(cl, aes(umap1, umap2, colour = log10_tn5)) + geom_point(size = 0.3) +
      scale_colour_viridis_c() + labs(title = "log10 Tn5 insertions per cell") + theme_classic()
p3 <- ggplot(cl, aes(umap1, umap2, colour = tss_frac)) + geom_point(size = 0.3) +
      scale_colour_viridis_c() + labs(title = "fraction of insertions near TSS") + theme_classic()
ggsave("Root_rep1_UMAP_depth.pdf", p2, width = 7, height = 6)
ggsave("Root_rep1_UMAP_tss.pdf",   p3, width = 7, height = 6)

# ---- 4. save ----
saveRDS(soc[intersect(c("counts","meta","residuals","PCA","UMAP","Clusters","norm_method","rdMethod"), names(soc))],
        "Root_rep1.socrates_clustered.rds")
write.table(cl, "Root_rep1.clusters.tsv", sep = "\t", quote = FALSE)
