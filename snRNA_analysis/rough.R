library(Seurat)
paper <- readRDS("/data2/bfernando/ATAC_Seq/paper_GEO/GSE270392_Gm_atlas_Root.rna.seurat.obj.rds")

head(colnames(paper))        # barcodes (cell names)
table(paper$sampleID)        # how many per replicate: rt3 2813, rt4 4683
head(paper@meta.data)        # per-nucleus info: nUMI, nGene, cluster, ...