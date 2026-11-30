# Root scATAC + snRNA analysis checklist (Wm82.a6)

Work through these one at a time. Tick a box by changing `[ ]` to `[x]`.

**Why ATAC matters next to our PIPseq work:** PIPseq (like snRNA) tells us *which genes are on* in each cell.
scATAC tells us *which DNA regions are open* — the switches (promoters, enhancers) and the transcription
factors (TFs) that turn those genes on. Items marked ★ are things RNA-only data (PIPseq) **cannot** show.

---

## Stage 0 — Data ready

- [x] Remap root scATAC (5 reps) + snRNA (2 reps) onto Wm82.a6 with Cell Ranger
- [x] Check SRA runs against the paper (all snRNA match except root rep3/rep4 → different libraries; we analyse ours)
- [x] Socrates on root ATAC rep1 (4,760 nuclei, 8 clusters)
- [ ] Socrates on root ATAC rep2–rep5 (`scripts/socrates/run_socrates.sh Root repN`)
- [ ] *(optional)* Root ATAC barcode check vs paper (`paper_check/check_root_atac_barcodes.R`)

## Stage 1 — snRNA: find the cell types

- [ ] Filter nuclei: Cell Ranger's call + QC (organelle < 15%, complexity, doublets) — `snRNA_analysis/02_filter_nuclei.R`
- [ ] Merge rep3 + rep4, Harmony batch correction, cluster, UMAP
- [ ] Marker genes per cluster
- [ ] Name cell types with known root markers (epidermis / root hair, cortex, endodermis, pericycle, stele, phloem, xylem, meristem, root cap)

## Stage 2 — scATAC: merge and cluster

- [ ] Merge Socrates reps 1–5, Harmony, cluster, UMAP
- [ ] Gene accessibility score per gene per nucleus
- [ ] Check known markers are *open* in the expected clusters

## Stage 3 — Connect ATAC and RNA

- [ ] Label transfer RNA → ATAC (template: paper's `Label_transfer_snRNA_scATAC_Seurat.R`)
- [ ] Confusion table: ATAC clusters × predicted cell types; joint UMAP
- [ ] Call ACRs per cell type (pseudobulk) → root regulatory map on a6

## Stage 4 — Findings only ATAC can give ★

- [ ] ★ **Cell-type-specific ACRs** — regulatory regions open in only one cell type (e.g. endodermis-only enhancers)
- [ ] ★ **TF motif activity per cell type** (chromVAR) — which TF families drive each cell type, even when the TF itself is too lowly expressed to see in RNA
- [ ] ★ **"Open but not expressed" genes** — primed genes, repressed genes, distal enhancers (4-quadrant open/closed × expressed/silent per cell type)
- [ ] ★ **Primed chromatin along development** — regions that open *before* their genes switch on (meristem → differentiated cells)
- [ ] ★ **Enhancer → gene links** — pair distal ACRs with genes expressed in the same cell type
- [ ] ★ **TF → target networks** — TF motif in a cell-type ACR + target gene expressed there = candidate regulatory edge
- [ ] ★ **Transposable elements as switches** — which TE families carry cell-type-specific ACRs

## Stage 5 — What the new genome (a6) adds ★

- [ ] ★ ACRs in regions that were gaps / misassembled in Wm82 v4 (new regulatory elements)
- [ ] ★ Open regions with **no annotated gene** → candidate missing genes / non-coding RNAs (check Helixer vs Phytozome, and snRNA read pile-ups)
- [ ] Phytozome vs Helixer annotation: which gives better marker / gene-accessibility results

## Stage 6 — Compare with the paper

- [ ] Cell types: label transfer from the paper's root RNA object onto our data
- [ ] Cell-type proportions: ours vs theirs
- [ ] Marker gene overlap per cell type
- [ ] ACR overlap: lift their v4 ACRs to a6, count shared / new / lost

## Stage 7 — Bring it back to PIPseq ★

- [ ] ★ **Use this atlas as a reference for our PIPseq data** — transfer cell-type labels onto PIPseq clusters
- [ ] ★ **Explain PIPseq clusters with regulators** — for each PIPseq cell type, list the TF motifs / ACRs that are active there (from ATAC)
- [ ] ★ **PIPseq marker genes → their switches** — for each marker found in PIPseq, show which ACRs control it and in which cells they open

## Stage 8 — Traits and applications

- [ ] ★ Overlap soybean GWAS / QTL variants with cell-type ACRs → which cell types a trait variant probably acts in
- [ ] ★ Cell-type ACR sequences as training data / labels for RootGPT
- [ ] Repeat for nodule (mapping now) → root vs nodule regulatory differences

---

**Repo:** scripts live next to this file — `scripts/`, `scripts/socrates/`, `snRNA_analysis/`, `paper_check/`.
