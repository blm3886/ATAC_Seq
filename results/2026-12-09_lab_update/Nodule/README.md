# Nodule: does chromatin accessibility (scATAC) match the snRNA cell types?

Lab update, 9 Dec 2026. Data: Zhang et al. 2025 *Cell* (GEO GSE270392), remapped to **Wm82.a6** (Phytozome Wm82.a6.v1 annotation, 48,387 genes).

| | scATAC | snRNA |
|---|---|---|
| Replicates | rep1–rep3 | rep1, rep2 |
| Nuclei | 22,161 | 8,750 |
| Clusters | 14 (ATAC 1–14) | 20 (cluster 0–19) |

Cell types are shown as **cluster numbers only**. No cell-type names have been assigned yet.

## What was done

The method is the same as for Root (see `../Root/README.md` for details):

1. **ATAC clusters** come from ATAC alone (Socrates, with Harmony across replicates).
2. **RNA clusters** come from snRNA expression (Seurat, with Harmony).
3. Each ATAC nucleus gets a gene accessibility table: fragments over the gene body + 500 bp upstream.
4. **Label transfer** (Seurat, 1,500 variable genes) assigns each ATAC nucleus to an RNA cluster with a prediction score. A score ≥ 0.5 counts as **confident**; this cutoff is the one in the paper's code.

**Confident ATAC nuclei: 13,024 of 22,161 (59%).**

## 1. ATAC clusters vs predicted RNA clusters

![heatmap](atac_clusters_vs_rna_cell_types.png)

Each square shows the **fraction of that ATAC cluster's confident nuclei** assigned to that RNA cluster, so each row adds up to 1. The numbers are in `atac_clusters_vs_rna_cell_types.csv`.

| | Root | **Nodule** | Hypocotyl |
|---|---|---|---|
| ATAC clusters with ≥ 80% of nuclei in one RNA cluster | 3/16 | **6/14** | 13/17 |
| ATAC clusters with ≥ 50% in one RNA cluster | 8/16 | **11/14** | 14/17 |
| Weighted purity | 0.63 | **0.78** | 0.87 |
| Confident nuclei | 19% | **59%** | 66% |

Agreement in Nodule is intermediate: better than Root, weaker than Hypocotyl.

## 2. Replicate mixing in the ATAC clusters

![replicate share](atac_clusters_replicate_share.png)

![UMAP by replicate](atac_umap_by_replicate_split.png)

Share of each replicate in each ATAC cluster (`atac_clusters_replicate_share.csv`):

- ATAC cluster **4** is **100% rep1**, and ATAC **8** is **81% rep1**.
- ATAC clusters **1** and **13** contain almost **no rep1** (0–1%). ATAC **10** and **12** are also low in rep1 (8–10%).
- The other clusters mix all three replicates.

This happens after Harmony correction. As in Root, it may be a batch effect or a real difference in composition; this has not been tested yet.

## 3. ATAC vs RNA per gene

Per gene, ATAC and RNA averages per cell type (14 RNA clusters with ≥ 50 nuclei in both assays) were correlated across cell types (`atac_vs_rna_correlation_summary.csv`):

| Genes | Number | Median correlation | Share above 0.5 |
|---|---|---|---|
| Variable genes not used for label transfer | 1,500 | 0.48 | 48% |
| …of which transcription factors | 130 | 0.48 | 49% |
| Other expressed genes | 8,336 | 0.30 | 29% |
| Random baseline (cell types shuffled) | 1,500 | 0.00 | 4% |

## Files

| File | What |
|---|---|
| `atac_clusters_vs_rna_cell_types.png/.csv` | heatmap and its fractions |
| `atac_clusters_replicate_share.png/.csv` | replicate share per ATAC cluster |
| `atac_umap_by_replicate.png`, `_split.png` | ATAC UMAP coloured by replicate |
| `atac_vs_rna_correlation_summary.csv` | per-gene ATAC vs RNA correlation, summary |

Made by `integration/01`–`02` and `08_agreement_plots.R`.
