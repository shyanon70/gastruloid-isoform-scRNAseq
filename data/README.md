# data/

Data files are **not** stored in this repository (they are too large for GitHub
and raw sequencing data belongs in a public archive). Place the files below in
this folder; every notebook in `analysis/` reads from and writes to it.

## Inputs

| File | Source | Used by |
|---|---|---|
| `gastruloid1/`, `gastruloid2/` (10x `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`) | Reference BMP4 gastruloid scRNA-seq, Minn et al. 2020, *eLife* 9:e59445 | 01 |
| `NYU_m84190_240730_184722_s4_gene_count_matrix_ed3.csv` | ArgenTAG / FLAMES gene count matrix (24,707 genes × 10,389 cells) | 02, 03 |
| `NYU_m84190_240730_184722_s4_transcript_count_matrix_ed3.csv` | ArgenTAG / FLAMES transcript count matrix (63,578 transcripts × 10,389 cells) | 03 |
| `NYU_m84190_240730_184722_s4_isoform_annotated_ed3.gff3` | FLAMES isoform annotation | 05 |
| `gencode.v44.annotation.gtf.gz` | [GENCODE v44](https://www.gencodegenes.org/human/release_44.html) | 07 (builds `transcript_info.rds`) |
| `gene_annotations.rds` | biomaRt Ensembl ID → HGNC symbol table (query code in 02/03) | 02, 03, 05 |

## Intermediate objects (created by the notebooks)

| File | Created by | Used by |
|---|---|---|
| `ref_gastruloid1.rds`, `ref_gastruloid2.rds`, `combined_ref.rds`, `integrated_ref_data.rds` | 01 | 02, 04 |
| `gene_argen_original.rds`, `gene_argen.rds` | 02 | 04, 05 |
| `transcript_argen.rds`, `tx_df_mapped.rds` | 03 (needs `gene_argen.rds` from 02) | 05, 07 |
| `integrated_gene_ref_predicted.rds` | 04 | — |
| `combined_seurat.rds`, `gene_markers.rds`, `tx_markers.rds` | 05 | 06, 07 |
| `transcript_info.rds`, `det_markers.rds`, `scht_obj_det.rds`, `tc_data_det.rds` | 07 | 05 (DLL3 plots), 07 |

## Data availability

Raw PacBio HiFi reads and processed count matrices: **TODO — add GEO/SRA
accession once deposited.**
