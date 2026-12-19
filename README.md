# KA′/KA″ single-cell analysis: code

Code for: Pfitsch, S., Köhler, M., Cosacak, M. I., Takamiya, M., Kizil, C. and Rastegar, S. "Distinct developmental origins are linked to differential use of shared transcription factors in zebrafish cerebrospinal fluid-contacting neurons" (bioRxiv, doi:10.64898/2026.12.07.771947; revised version submitted to Biology Open).

The code is available at https://github.com/micosacak/KA_neurons and archived at Zenodo (https://doi.org/10.5281/zenodo.25294673).

## Use of generative AI

The generative AI assistant Claude (Anthropic) was used to help write and run the analysis code. All analyses, code and results were checked by the authors. The code runs on the published data only (see below).

## Data

- sox1a:eGFP scRNA-seq at 1, 2, 3 and 5 dpf: GEO GSE226494 (GSM7077907–GSM7077910), filtered 10x matrices (Chen et al., 2023, iScience 26, 107342).
- Daniocell atlas: Daniocell2023_SeuratV4.rds and cluster_annotations.csv from https://daniocell.nichd.nih.gov (GEO GSE223922; Sur et al., 2023, Dev. Cell).
- Human transcription factor list (`scripts/sox1a/hs_tfs.txt`, 1,839 genes): the list distributed with pySCENIC (Aibar et al., 2017, Nat. Methods 14, 1083-1086).
- GO annotations (revision only): Ensembl BioMart, release 116, downloaded with `revision/sox1a/r7a_fetch_GO_biomart.py`.

No other data are needed. `scripts/sox1a/KA_cells_used_in_paper.csv` lists the 3,003 KA cells of the paper (barcode and subtype), `scripts/sox1a/KA_umap_used_in_paper.csv` their UMAP coordinates in Fig. 1, and `scripts/daniocell/Daniocell_KA_subclusters_used_in_paper.csv` the sub-cluster and subtype of the 333 Daniocell KA cells.

## Folder structure

```
scripts/sox1a/      analyses of the sox1a:eGFP data in the first submission (01-11)
scripts/daniocell/  analyses of the Daniocell atlas in the first submission (01-08)
revision/sox1a/     new analyses for the revision (r0-r7)
revision/daniocell/ new Daniocell analyses for the revision (r5, r6)
revision/figures/   Figs S1, S3 and S4 of the revised manuscript
```

## Original analyses (scripts/)

sox1a:eGFP data, in this order (run in `scripts/sox1a/`, where `KA_cells_used_in_paper.csv` and `hs_tfs.txt` are):

1. `01_load_qc.py <folder with the four 10x matrices>`: load, quality control (>400 genes, <10% mitochondrial reads), normalisation
2. `02_cluster.py`: variable genes, PCA, Leiden clustering (resolution 1.0)
3. `03_identify_KA_and_TF_annotation.py`: KA clusters (pkd2l1 in >=50% of cells), KA′/KA″ assignment (urp1 versus sst1.1), TF annotation (`hs_tfs.txt`)
4. `04_doublets_qc.py`: Scrublet doublet removal
4b. `04b_ka_umap.py`: UMAP of the KA cells for display (`pub/ka_clean_umap.h5ad`, needed by the figure scripts). The neighbourhood graph is that of script 02 (15 nearest neighbours on 30 principal components). The 2D layout of the paper was computed interactively and its settings were not kept; with `KA_umap_used_in_paper.csv` in the working folder, the script uses exactly the coordinates of the paper.
5. `05_pseudobulk_DE.py`: stage-paired pseudobulk DESeq2 (Tables S2, S3)
6. `06_covariation_subsampling.py`: metacell co-variation with 80% subsampling (Table S4)
7. `07_figures.py`, `11_figure2_reordered.py`, `10_figure4_figure6.py`: Figs 1-4; `12_figure6_model.py`: Fig. 6 (working model, drawn as SVG; PDF and PNG need rsvg-convert)
8. `08_stage_resolved.py`, `09_figureS2.py`: stage-resolved data (Table S1) and its figure

Leiden cluster numbers can differ between computers and package versions. Script 03 therefore finds the KA clusters from marker genes, not from cluster numbers. With `KA_cells_used_in_paper.csv` in the working folder, scripts 03 and 04 use exactly the cells of the paper.

Daniocell, in this order:

1. `01_extract_KA_cells.py` with `rdsread.py`: reads the uncompressed Seurat .rds and extracts clusters glia.30 (KA) and glia.22 (lateral floor plate) without loading the whole object
2. `01b_subcluster_KA_cells.py`: builds `dc.h5ad` (counts recovered as expm1(value) x nCount_RNA / 10,000) and `dc_ka.h5ad`, and sub-clusters the 333 KA cells (2,000 variable genes, 15 principal components, 15 neighbours, Leiden resolution 0.8). The sub-clustering of the first submission was run interactively and its code was not kept; these settings reproduce it with an adjusted Rand index of 0.82. With `Daniocell_KA_subclusters_used_in_paper.csv` in the working folder, the script uses exactly the sub-clusters of the paper (159 KA′, 123 KA″, 51 unassigned).
3. `02_replication_DE.py`: KA′/KA″ assignment and pseudobulk DESeq2 (Table S5)
4. `03_replication_covariation.py`: co-variation (metacells of about three cells)
5. `04_figureS1.py`: Fig. S5 (written as `FigureS5.png` and `.pdf`)
6. `05_extract_early_spinal.py`, `05b_build_early_anndata.py`: spinal cord cells up to 36 hpf
7. `06_precursors_overview.py`, `07_precursor_lineage_TF_onset.py`: precursor analysis (Table S6)
8. `08_figure5.py`: Fig. 5

Tested from the GEO matrices on a clean installation (Python 3.13, packages of `requirements.txt`): scripts 01-05 give 21,426 cells after quality control and the 3,003 KA neurons of the paper (2,074 KA′, 929 KA″); with PyDESeq2 0.7.0, 706 of the 712 different genes of Table S2 (PyDESeq2 0.5.4) are recovered.

The scripts read and write files in the working folder (for example `all.h5ad`, `clust.h5ad`, `pub/`). Adapt the paths if you use other folders.

## Revision analyses (revision/)

Put the input files in `data/sox1a/` and `data/daniocell/` inside this folder (or set `KA_DATA` and `DC_DATA` to other folders). The sox1a scripts need `clust.h5ad` and `ka_clean.h5ad` (from scripts 02 and 04; `ka_clean.h5ad` may also be in `data/sox1a/pub/`) and `pub/pseudobulk_DE_all_genes.csv` (script 05). The Daniocell scripts need `dc_ka.h5ad`, `daniocell_pseudobulk.csv` and `early/early_le24.h5ad` (Daniocell scripts 01, 01b, 02, 06 and 07). Tables are written to `revision_out/` and figures to `revision_figures/` in this folder (or to `KA_OUT`, `DC_OUT` and `FIG_OUT`). Each script can be started from any folder.

```
cd revision/sox1a
python r1_cell_cycle.py                         # cycling cells (Fig. S3C)
python r2_de_robustness.py                      # DESeq2 without 1 dpf and without cycling cells (Fig. S3B)
python r3_markers_correlation_coexpression.py   # marker ranking (Table S2b), profile and cross-stage correlation (Fig. S3D, Table S1d), co-expression of the four TFs (Fig. S3E)
python r4_pseudotime.py                         # diffusion pseudotime within each subtype (response to the reviewers only)
python r7a_fetch_GO_biomart.py                  # GO annotations from Ensembl BioMart (needs internet)
python r7_GO_enrichment_dotplot.py              # GO enrichment (Table S2c) and dot plot data (Fig. S4)
cd ../daniocell
python r6_daniocell_subcluster_params.py        # sub-clustering settings
python r5_daniocell_revision.py                 # neuropeptide-only assignment (Table S5c), metacells, precursors without TF selection (Fig. S3F, Table S6)
cd ../figures
python fig_revision_supplement.py               # Figs S3 and S4
python figS1_workflow_KA_selection.py           # Fig. S1 (A, workflow; B-E, KA cell selection)
```

`r0_common.py` holds the shared functions (loading, pseudobulk, stage-paired DESeq2).

The supplementary figure scripts (`09_figureS2.py`, `04_figureS1.py`, `fig_revision_supplement.py`, `figS1_workflow_KA_selection.py`) write PNG files at 600 dpi and PDF files, at the size of the published figures (at most 180 mm wide), in Liberation Sans (DejaVu Sans if it is not installed).

## Software

See `requirements.txt`. The revision analyses were run with Python 3.13, scanpy 1.13.1, PyDESeq2 0.7.0, scikit-learn 1.9.1, statsmodels 0.15.0 and leidenalg 0.12.0. The re-run of the full DESeq2 analysis with PyDESeq2 0.7.0 recovered 706 of the 712 genes of Table S2 (PyDESeq2 0.5.4), with identical fold changes (r = 1.00).

## Licence

MIT (see LICENSE)

## Versions

- v1.0 (BiO revision, 16 Dec 2026): first public release.
- v1.1 (18 Dec 2026): adds `scripts/sox1a/04b_ka_umap.py` and `KA_umap_used_in_paper.csv`, which make the KA UMAP file used by the figure scripts (in v1.0 this file had to be supplied); supplementary figure scripts draw the figures at the published size, 600 dpi, with PDF output; adds adjustText to `requirements.txt`; adds M. Takamiya to the author list; removes an unused line from `02_cluster.py`. Figure numbers follow the revised manuscript (supplementary figures numbered in order of citation: robustness S3, dot plot and GO S4, Daniocell S5), and `04_figureS1.py` now writes `FigureS5`; the main figure scripts (07, 08, 10, 11) write PNG files at 600 dpi and PDF files in Liberation Sans (Arial metrics), separate the labels of gata3 and of gata2a, tal1 and tal2 in Fig. 3A, and label the precursor groups of Fig. 5A "marker-positive", as in the text; the working model of Fig. 6 is now drawn by `12_figure6_model.py` (the draft model at the end of script 10 was removed); the README names the source of the transcription factor list. No analysis or result changed.
