# Root: does chromatin accessibility (scATAC) match the snRNA cell types?

Lab update, 9 Dec 2026. Data: Zhang et al. 2025 *Cell* (GEO GSE270392), remapped to **Wm82.a6** (Phytozome Wm82.a6.v1 annotation, 48,387 genes).

| | scATAC | snRNA |
|---|---|---|
| Replicates | rep1–rep5 | rep3, rep4 |
| Nuclei | 41,312 | 13,305 |
| Clusters | 16 (ATAC 1–16) | 23 (cluster 0–22) |

Cell types are shown as **cluster numbers only**. No cell-type names have been assigned yet.

## What was done

1. **ATAC clusters**: made from ATAC alone (Socrates: 500-bp windows → TF-IDF → SVD → Harmony across replicates → Louvain). No RNA information is used.
2. **RNA clusters**: snRNA nuclei clustered on expression (Seurat: 3,000 variable genes → PCA → Harmony → clustering).
3. **Gene accessibility table**: for every ATAC nucleus, the number of fragments overlapping each gene (gene body + 500 bp upstream). This gives a genes × nuclei table, like an RNA counts table.
4. **Label transfer** (Seurat `FindTransferAnchors` with CCA on 1,500 variable genes, then `TransferData`): pairs of similar ATAC and RNA nuclei (anchors) are found, and each ATAC nucleus gets the RNA cluster of its most similar RNA nuclei plus a **prediction score** (0–1). Nuclei with a score ≥ 0.5 are called **confident**; this cutoff is the one in the paper's code.

**Confident ATAC nuclei: 7,750 of 41,312 (19%).**

## 1. ATAC clusters vs predicted RNA clusters

![heatmap](atac_clusters_vs_rna_cell_types.png)

Each row is one ATAC cluster (n = its confident nuclei). Each square shows the **fraction of that ATAC cluster's nuclei** assigned to that RNA cluster, so each row adds up to 1. Values under 0.05 are not printed. The numbers are in `atac_clusters_vs_rna_cell_types.csv`.

| | Root |
|---|---|
| ATAC clusters with ≥ 80% of nuclei in one RNA cluster | 3 / 16 |
| ATAC clusters with ≥ 50% in one RNA cluster | 8 / 16 |
| Weighted purity (share of confident nuclei in their ATAC cluster's main RNA cluster) | 0.63 |

**Agreement is weak in Root.** Most ATAC clusters spread across several RNA clusters. Nodule (0.78) and Hypocotyl (0.87) agree much better.

## 2. Replicates do not mix in the ATAC clusters

![replicate share](atac_clusters_replicate_share.png)

![UMAP by replicate](atac_umap_by_replicate_split.png)

Share of each replicate in each ATAC cluster (`atac_clusters_replicate_share.csv`; the "All nuclei" bar is the expected share):

- ATAC clusters **1, 3, 10, 11, 13 and 14** contain **no rep1/rep2 nuclei**; they are made only of rep3–5.
- ATAC cluster **9** is made only of **rep1/rep2** (56% / 44%).

Harmony was already applied across replicates, so this split remains after correction. It may be a batch effect (rep1/2 vs rep3–5) or a real difference in cell composition between the samples. This has not been tested yet. It could explain part of the weak agreement in section 1.

## 3. ATAC vs RNA per gene

For each gene, the average per cell type was computed in both assays (all nuclei of a cell type pooled, counts per million, log2), using the **18 RNA clusters with ≥ 50 nuclei in both assays**. Then the ATAC and RNA averages were correlated across those cell types (`atac_vs_rna_correlation_summary.csv`):

| Genes | Number | Median correlation | Share above 0.5 |
|---|---|---|---|
| Variable genes not used for label transfer | 1,499 | 0.40 | 34% |
| …of which transcription factors | 58 | 0.43 | 41% |
| Other expressed genes | 15,758 | 0.25 | 20% |
| Random baseline (cell types shuffled) | 1,499 | −0.01 | 2% |

## 4. Genes variable in RNA but flat in ATAC

![variable RNA flat ATAC](variable_rna_flat_atac_examples_table.png)

**666 genes** have an RNA range across cell types in the top 25% and an ATAC range in the bottom 25%. These cutoffs were chosen for this analysis and are not from the paper. Five examples are shown.

How to read the table:
- The numbers are the average per cell type (log2 CPM). In the **green-outlined** rows they are RNA expression; in the **orange-outlined** rows they are ATAC fragments over the gene body + 500 bp.
- The colour shows each cell type against the gene's own average: red is higher, blue is lower.

For example, Glyma.10G013900 differs about 42× between cell types in RNA but only about 1.4× in ATAC. Glyma.03G173300 and Glyma.19G174200 (closest Arabidopsis gene: ZAT11) peak strongly in RNA cluster 7, while their ATAC stays flat.

## 5. Genes not variable in RNA (not HVGs) but with an ATAC pattern

![non-HVG examples](non_hvg_examples_table.png)

The table reads the same way as in section 4.

- Of 38,005 genes outside the 3,000 snRNA variable genes (HVGs), **838** show a reproducible ATAC pattern across cell types. Reproducible means the pattern in two random halves of the nuclei correlates at r ≥ 0.8, the range is at least 2×, and the ATAC signal is high enough.
- Only **56** of these have **one cell type clearly above the rest** (at least 1.4× the next cell type, RNA pattern not reproducible). Six are shown, one per cell type.
- These genes are detected in only **0.5–5% of RNA nuclei**. In 5 of the 6, the few RNA reads that exist peak in the **same cell type** as ATAC. ATAC shows the cell-type pattern clearly where the RNA is too sparse for the gene to be called variable.
- All cutoffs were chosen for this analysis and are not from the paper.

## Files

| File | What |
|---|---|
| `atac_clusters_vs_rna_cell_types.png/.csv` | heatmap and its fractions |
| `atac_clusters_replicate_share.png/.csv` | replicate share per ATAC cluster |
| `atac_umap_by_replicate.png`, `_split.png` | ATAC UMAP coloured by replicate, with one panel per replicate in `_split` |
| `atac_vs_rna_correlation_summary.csv` | per-gene ATAC vs RNA correlation, summary |
| `variable_rna_flat_atac_examples_table.png/.csv` | section 4 example genes |
| `non_hvg_examples_table.png/.csv` | section 5 example genes |

Made by `integration/01`–`02` (gene accessibility, label transfer, correlation), `08_agreement_plots.R`, `09_disagreement_examples.R` and `10`/`11_non_hvg_*.R`.
