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
| `scATAC/Root/rep1/socrates/*.R` | Socrates clustering of root scATAC rep1 |
| `snRNA_analysis/` | snRNA analysis in R (Seurat): nuclei calling, QC, clustering |
| `notebooks/` | Exploration notebooks |

## Tools

- Cell Ranger ATAC 2.2.0, Cell Ranger 10.1.0
- Socrates (R 4.5), Seurat 5, Signac, Harmony
