# Hypocotyl: does chromatin accessibility (scATAC) match the snRNA cell types?

Lab update, 9 Dec 2026. Data: Zhang et al. 2025 *Cell* (GEO GSE270392), remapped to **Wm82.a6** (Phytozome Wm82.a6.v1 annotation, 48,387 genes).

| | scATAC | snRNA |
|---|---|---|
| Replicates | rep1–rep3 | rep1, rep2 |
| Nuclei | 21,967 | 10,092 |
| Clusters | 17 (ATAC 1–17) | 20 (cluster 0–19) |

Cell types are shown as **cluster numbers only**. No cell-type names have been assigned yet.

## What was done

The method is the same as for Root (see `../Root/README.md` for details):

1. **ATAC clusters** come from ATAC alone (Socrates, with Harmony across replicates).
2. **RNA clusters** come from snRNA expression (Seurat, with Harmony).
3. Each ATAC nucleus gets a gene accessibility table: fragments over the gene body + 500 bp upstream.
4. **Label transfer** (Seurat, 1,500 variable genes) assigns each ATAC nucleus to an RNA cluster with a prediction score. A score ≥ 0.5 counts as **confident**; this cutoff is the one in the paper's code.

**Confident ATAC nuclei: 14,419 of 21,967 (66%).**

## 1. ATAC clusters vs predicted RNA clusters

![heatmap](atac_clusters_vs_rna_cell_types.png)

Each square shows the **fraction of that ATAC cluster's confident nuclei** assigned to that RNA cluster, so each row adds up to 1. The numbers are in `atac_clusters_vs_rna_cell_types.csv`.

| | Root | Nodule | **Hypocotyl** |
|---|---|---|---|
| ATAC clusters with ≥ 80% of nuclei in one RNA cluster | 3/16 | 6/14 | **13/17** |
| ATAC clusters with ≥ 50% in one RNA cluster | 8/16 | 11/14 | **14/17** |
| Weighted purity | 0.63 | 0.78 | **0.87** |
| Confident nuclei | 19% | 59% | **66%** |

**Hypocotyl shows the clearest agreement of the three tissues.** Most ATAC clusters, which were made without any RNA information, map almost entirely onto one RNA cluster, giving a near-diagonal heatmap. ATAC 4 and ATAC 10 both map to RNA cluster 1. ATAC 3 and ATAC 5 are mixed.

## 2. Replicate mixing in the ATAC clusters

![replicate share](atac_clusters_replicate_share.png)

![UMAP by replicate](atac_umap_by_replicate_split.png)

Share of each replicate in each ATAC cluster (`atac_clusters_replicate_share.csv`):

- **All replicates mix well** in every cluster except ATAC **14** (98% rep3; 513 nuclei, of which 32 are confident).
- Unlike Root and Nodule, the ATAC clusters here do not follow replicate groups. This may be part of why agreement with RNA is best in Hypocotyl.

## 3. ATAC vs RNA per gene

Per gene, ATAC and RNA averages per cell type (18 RNA clusters with ≥ 50 nuclei in both assays) were correlated across cell types (`atac_vs_rna_correlation_summary.csv`):

| Genes | Number | Median correlation | Share above 0.5 |
|---|---|---|---|
| Variable genes not used for label transfer | 1,498 | 0.56 | 58% |
| …of which transcription factors | 102 | 0.60 | 64% |
| Other expressed genes | 12,887 | 0.37 | 35% |
| Random baseline (cell types shuffled) | 1,498 | 0.00 | 3% |

## Files

| File | What |
|---|---|
| `atac_clusters_vs_rna_cell_types.png/.csv` | heatmap and its fractions |
| `atac_clusters_replicate_share.png/.csv` | replicate share per ATAC cluster |
| `atac_umap_by_replicate.png`, `_split.png` | ATAC UMAP coloured by replicate |
| `atac_vs_rna_correlation_summary.csv` | per-gene ATAC vs RNA correlation, summary |

Made by `integration/01`–`02` and `08_agreement_plots.R`.
