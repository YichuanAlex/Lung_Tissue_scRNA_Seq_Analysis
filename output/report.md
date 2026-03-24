Title: Treg TCR Clonality and Lung Treg Programs from Paired BALF/Blood and Lung scRNA-seq Data

Overview
- Objective: quantify whether BALF Treg cells share and expand TCR clonotypes with peripheral blood Treg cells in two paired cases; profile Treg numbers, clusters, and functional programs in a lung dataset (one patient plus healthy controls).
- Input data: 10x Genomics matrices and VDJ integration sheets under dataset/blood+BALF and dataset/features.tsv.
- All results in this report are derived from the concrete files in the output folder at generation time.

Key Definitions
- Treg: CD4+ and FOXP3+ within T cells (CD3D/TRAC gate).
- CLA+ Treg: Treg and HLA-DR positive (HLA-DRA or HLA-DRB1 > 0).
- Expanded clonotype: clonotype size > 1 within a tissue.

Paired BALF vs Blood: Treg TCR Sharing and Expansion
- Total Treg counts (from merged_cells_metadata.tsv):
  - BALF: 49 cells
  - Blood: 105 cells
- Total CLA+ Treg counts:
  - BALF: 43 cells
  - Blood: 79 cells
- TCR similarity metrics (from TCR_similarity_metrics.tsv):
  - Treg BALF vs Blood
    - Jaccard index: 0.0086
    - Morisita-Horn index: 0.1504
    - Shared clonotypes: 1
  - CLA+ Treg BALF vs Blood
    - Jaccard index: 0.0115
    - Morisita-Horn index: 0.1839
    - Shared clonotypes: 1
- Identity of the shared clonotype in both analyses:
  - TRA:CAPGGTSYGKLTF | TRB:CASSQVQGLFSYNEQFF
  - Sizes (from Treg_shared_clonotypes_BALF_vs_Blood.tsv and CLA_Treg_shared_clonotypes_BALF_vs_Blood.tsv): BALF=1, Blood=1
  - Expansion among shared clonotypes: 0% in both tissues (n=0/1 in BALF, n=0/1 in Blood)
- Interpretation: there is minimal cross-tissue sharing of Treg clonotypes, and the single shared clonotype is a singleton in both tissues, providing no evidence of clonal expansion in BALF attributable to a blood-derived clone in this dataset.

Clone Size Distributions and Additional CD8-style Panels for Treg
- Clone size distributions and rank-abundance:
  - BALF: BALF_Treg_clone_size_distribution.png; BALF_Treg_rank_abundance.png
  - Blood: Blood_Treg_clone_size_distribution.png; Blood_Treg_rank_abundance.png
  - Patterns are sparse with few integer clone sizes and a steep drop-off in rank-abundance, consistent with singleton-dominated Treg repertoires here.
- Identical TCR pairs across tissues: Tissue_identical_TCR_pairs_heatmap.png shows counts of cell pairs with identical clonotypes within and across BALF and blood.
- Cluster-wise fraction clonal vs shared: Cluster_clonal_vs_shared_scatter.png plots, for each Treg cluster, the % of cells that are clonal and the % that belong to clonotypes shared across BALF and blood. Labels and axes are constrained within the frame for readability.

Lung Dataset: Treg Abundance, Clusters, and Gene Programs
- Total lung Treg cells (from Lung_Treg_metadata.tsv): 6 cells
  - Clusters: C1=5, C0=1 (Lung_Treg_cells_by_cluster.png)
- UMAP and dot plots (cluster-level):
  - UMAP: Lung_Treg_UMAP_clusters.png (small-n safe PCA/TSNE)
  - Functional markers (FOXP3, IL2RA, CTLA4, IKZF2, TIGIT, LAG3): Lung_Treg_function_markers_dotplot.png
  - Chemokine/homing (CCR7, CCR4, CCR8, CXCR3, CXCR5, SELL, SELPLG, ITGA4, ITGB7, S1PR1): Lung_Treg_homing_dotplot.png
  - Cytokines (IL10, TGFB1, TNF, IFNG, IL1B, IL6, CCL2): Lung_Treg_inflammation_dotplot.png
- Interpretation: the lung dataset contains a very small Treg population. Cluster-level dotplots, constructed with normalized log1p expression, indicate typical Treg markers with modest detection rates consistent with low cell numbers. These plots are intended to show marker presence patterns rather than statistical significance at such small n.

Methods Summary
- Data ingestion:
  - 10x feature-barcode matrices read from:
    - BALF: BALF/Summary/mRNA/1_Cellranger_result/HYC_BALF/sample_filtered_feature_bc_matrix
    - Blood: skin+blood/mRNA/1_Cellranger_result/HYC_Blood/sample_filtered_feature_bc_matrix
    - Lung dataset: features.tsv folder (features.tsv(.gz), barcodes.tsv(.gz), matrix.mtx(.gz))
  - VDJ mapping:
    - Union of addTCR and match.TCR sheets; barcode suffix normalized by prefix; sample filtered (HYC_BALF, HYC_Blood).
    - clonotype key: cdr3s_aa normalized (uppercased and order-insensitive); falls back to clonotype_id if cdr3s_aa unavailable.
- Normalization:
  - Library-size scaling to 10k counts and log1p transform.
- Gating:
  - T cells: CD3D or TRAC > 0
  - CD4 positivity: CD4 > 0
  - Treg: CD4+ and FOXP3+
  - CLA+ Treg: Treg and HLA-DRA or HLA-DRB1 > 0
  - For the lung dataset only, an auxiliary permissive Treg gate was used (FOXP3+ OR IL2RA+ and IKZF2+) to mitigate small-n issues.
- Similarity metrics:
  - Jaccard index = |A ∩ B| / |A ∪ B| on sets of clonotypes
  - Morisita-Horn index on clonotype abundance distributions
- Clustering and plots:
  - PCA with adaptive components (<= min(n_cells - 1, n_features)), k-means with k in [2, 8] capped by n_cells, UMAP/TSNE for embedding.
  - Dotplots encode % expressing (size) and mean expression (color).
  - Bar/box/strip plots formatted with added margins, larger canvases, and non-overlapping annotations.

Figure Inventory
- Paired BALF vs Blood (Treg and CLA+ Treg):
  - clonotype distributions: BALF_Treg_clone_size_distribution.png; Blood_Treg_clone_size_distribution.png
  - rank-abundance: BALF_Treg_rank_abundance.png; Blood_Treg_rank_abundance.png
  - identical TCR pairs across tissues: Tissue_identical_TCR_pairs_heatmap.png
  - clonal fraction per cluster: BALF_Treg_clonal_fraction_by_cluster.png; Blood_Treg_clonal_fraction_by_cluster.png
  - shared-clone expansion: Treg_shared_clone_expansion_BALF_vs_Blood.png; CLA_Treg_shared_clone_expansion_BALF_vs_Blood.png
  - gene-set boxplots: BALF_Treg_gene_set_boxplots.png; Blood_Treg_gene_set_boxplots.png
  - Treg counts across tissues: treg_counts_BALF_vs_Blood.png
- Lung dataset:
  - counts and clusters: Lung_Treg_counts.png; Lung_Treg_cells_by_cluster.png; Lung_Treg_UMAP_clusters.png
  - dotplots: Lung_Treg_function_markers_dotplot.png; Lung_Treg_homing_dotplot.png; Lung_Treg_inflammation_dotplot.png

Tables
- merged_cells_metadata.tsv: per-cell metadata with binary gates and clonotype assignment
- TCR_similarity_metrics.tsv: Jaccard and Morisita-Horn outcomes and shared counts
- Treg_shared_clonotypes_BALF_vs_Blood.tsv and CLA_Treg_shared_clonotypes_BALF_vs_Blood.tsv: shared clonotype lists with sizes and expansion flags
- input_catalog.tsv: input file presence, sizes, and content previews
- tsv_audit.txt: post-run audit of TSV shapes and zero counts

Limitations and Notes
- VDJ linkage is partial by design (not every mRNA cell has captured TCR). The shared-clone results reflect clones confidently linked through cdr3s_aa mapping across addTCR/match.TCR sheets.
- The lung dataset has very few Tregs; plots emphasize qualitative patterns and are not powered for significance testing.
- Expansion is defined as size > 1. With singleton shared clonotypes, expansion bars will correctly read as 0.0%.

Reproducibility
- Script: treg_tcr_analysis.py in the project root orchestrates all steps and writes into output/.
- All figure captions are stored in captions.txt; input previews in input_previews/.
- Run command: python3 treg_tcr_analysis.py
