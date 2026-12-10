# gastruloid-isoform-scRNAseq

Long-read single-cell RNA-seq analysis of human ESC-derived gastruloids, comparing gene-level and isoform-level views of the same cells to study isoform usage across lineages.

## Workflow

Count matrices from the ArgenTAG long-read pipeline (PacBio Kinnex, [FLAMES](https://github.com/mritchielab/FLAMES)) are analyzed in R with [Seurat](https://satijalab.org/seurat/), [destiny](https://bioconductor.org/packages/destiny/), and [ScIsoX](https://github.com/ThaddeusWu/ScIsoX).

| Notebook | Step |
|---|---|
| `01_reference_gastruloid_processing.Rmd` | Reference gastruloid scRNA-seq ([Minn et al. 2020](https://doi.org/10.7554/eLife.59445)): QC, clustering, annotation, integration |
| `02_gene_level_qc_and_label_transfer.Rmd` | Gene-level QC, PCA/UMAP, reference label transfer |
| `03_transcript_level_qc.Rmd` | Transcript-level QC, PCA/UMAP |
| `04_query_reference_integration.Rmd` | Query–reference integration (supplementary) |
| `05_gene_vs_transcript_and_pseudotime.Rmd` | Gene vs transcript comparison, isoform detection, diffusion pseudotime |
| `06_gene_level_markers.Rmd` | Gene-level markers |
| `07_isoform_complexity_scisox.Rmd` | ScIsoX isoform complexity metrics and isoform usage plots |

Helper functions are in `analysis/R/`.

## Usage

```r
source("install_packages.R")
```

Put the input files listed in [`data/README.md`](data/README.md) into `data/`, then knit the notebooks in `analysis/` in order. Data files are not included in this repository.

## Acknowledgements

Department of Biology, New York University (Igor Dolgalev, Riccardo De Santis).
