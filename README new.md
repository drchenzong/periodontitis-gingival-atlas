# Revision analyses: human gingival single-cell atlas of periodontitis

These scripts extend the original analysis code (integration, annotation, CellChat,
trajectories, GSEA, NHANES and machine learning) that is archived in the same record.

## Scripts

| Script | Content |
|---|---|
| `R1_00_config.R` | Paths, packages, gene exclusion lists and helper functions for R1_01 and R1_02 |
| `R1_01_gene_symbol_harmonization_and_DEG.R` | Gene-symbol harmonization of the integrated and lineage objects; flag of dataset-specific genes; PD vs Control DEG per cell type and on all cells |
| `R1_02_composition_epithelium_figure1_lineages.R` | Within-dataset composition and Mantel-Haenszel tests (Supplementary Table S3); epithelial module scores (Supplementary Table S4); Figure 1I, 1J and 1L; lineage state composition, module scores and pseudotime by condition |
| `R2_00_config.R` | Paths, design settings and helper functions for R2_01 and R2_02 |
| `R2_01_classifier_and_GSE16134.R` | MTRNR2L check; random forest with bidirectional dataset-held-out validation (Supplementary Table S5); final 20-gene panel; evaluation of the panel-derived score in GSE16134 (Supplementary Table S6, Supplementary Figure S8A-C) |
| `R2_02_sensitivity_excluding_GSE207502.R` | Composition, expression and CellChat results recomputed without gse207502 (Supplementary Table S2) |
| `R2_03_figure_panels.py` | Figure 7B-D, Supplementary Figure S7B and S8D from the R2_01 outputs |

## Order

```
Rscript R1_01_gene_symbol_harmonization_and_DEG.R
Rscript R1_02_composition_epithelium_figure1_lineages.R
Rscript R2_01_classifier_and_GSE16134.R
Rscript R2_02_sensitivity_excluding_GSE207502.R
python R2_03_figure_panels.py results/R2 results/R2/figures
```

Run from the folder that contains the scripts. Results are written to `results/R1` and `results/R2`.

## Input data (`data/`)

1. `Integrated_Combined_Control_PD_Final.rds` and the four lineage objects
   (`Integrated_Tcell_reclustered_manual_annotated.rds`, `Integrated_Epi_reclustered_manual_annotated.rds`,
   `Integrated_B_reclustered_manual_annotated.rds`, `Integrated_Mono_reclustered_manual_annotated.rds`),
   produced by the original integration and annotation scripts from GSE164241, GSE152042, GSE207502 and byrd20.
2. `GSE16134_series_matrix.txt.gz` from GEO.
3. Optional: the original CellChat objects (`Integrated_cellchat_control_afterComputation.rds`,
   `Integrated_cellchat_pd_afterComputation.rds`) for the agreement check in R2_02.

R1_01 writes the harmonized objects to `data/harmonized/` and the list of dataset-specific genes to
`results/R1/dataset_specific_genes_flagged.csv`. This list is used as a fixed exclusion list by all later scripts.

## Software

R with Seurat v5, SeuratObject, randomForest, caret, pROC, limma, hgu133plus2.db, org.Hs.eg.db,
AnnotationDbi, monocle3, CellChat, dplyr, tidyr, purrr, ggplot2, svglite and openxlsx.
Python 3 with numpy, pandas, matplotlib and pyreadr.
