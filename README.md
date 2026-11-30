# Soybean single-cell ATAC + snRNA remap (Wm82.a6)

Remapping the soybean single-cell atlas (Zhang et al. 2025, *Cell*; GEO **GSE270392**)
onto the **Williams 82 a6** genome with the official Phytozome Wm82.a6.v1 annotation.
Root first, then the other tissues one at a time.

Only code is tracked here. Data lives on the server (`/data2/bfernando/ATAC_Seq`, `/data1/bfernando/...`).

## Layout

| Path | What |
|---|---|
| `samples.tsv` | All 43 runs (29 scATAC + 14 snRNA): tissue, rep, GSM, SRX, SRR |
| `scripts/process_tissue.sh` | One tissue at a time: download .sra -> FASTQ -> Cell Ranger -> clean up |
| `scripts/sra_to_fastqgz.sh` | Chunked .sra -> gzipped FASTQ (snRNA) |
| `scripts/download_sra.sh`, `scripts/process_root_reps.sh` | Earlier root-only scripts |
| `scripts/socrates/` | Socrates scATAC pipeline for any tissue/replicate: `run_socrates.sh <Tissue> <rep>` runs 01 Tn5 cut sites -> 02 call nuclei -> 03 clean/normalise/UMAP/doublets -> 04 cluster |
| `scATAC/Root/rep1/socrates/*.R` | Original (first) Socrates run on root rep1 |
| `snRNA_analysis/` | snRNA analysis in R (Seurat): nuclei calling, QC, clustering |
| `paper_check/` | Checks of the published GEO objects against the SRA reads |
| `notebooks/` | Exploration notebooks |

## Tools

- Cell Ranger ATAC 2.2.0, Cell Ranger 10.1.0
- Socrates (R 4.5), Seurat 5, Signac, Harmony
