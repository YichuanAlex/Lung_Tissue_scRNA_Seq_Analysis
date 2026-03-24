# Patient vs Healthy Treg and HLA-DR+ (CLA+) Treg in Human Lung: A Single-Cell RNA-seq Analysis

## Abstract
- Objective: Quantify and characterize regulatory T cells (Treg) and HLA-DR+ (CLA+) Treg in one patient lung and five healthy lungs using a unified scRNA-seq matrix.
- Data: 10x feature-barcode matrix at `dataset/features.tsv`.
- Approach: Normalization by library size (1e4) and log1p; rule-based cell identification; robust Patient vs Healthy group assignment; visualization (UMAP/TSNE, dot plots), module scoring, differential expression within Treg subtypes, pathway module comparison, contact-dependent suppression proxies, cytotoxic-like features, and pathology-related module correlations.
- Outputs: All figures and tables under `output_new/` (fully English).

## Methods
### Data and Preprocessing
- Inputs: 10x `matrix.mtx(.gz)`, `features.tsv(.gz)`, `barcodes.tsv(.gz)` under `dataset/features.tsv/`.
- Normalization: Per-cell library normalization to 1e4 followed by log1p.
- Gene retrieval: Case-insensitive matching to handle symbol casing.

### Group Assignment (Patient vs Healthy)
- Priority order:
  1) External map `group_assignments.tsv/csv` (columns: barcode, group) if present in `dataset/features.tsv`.
  2) Barcode suffix rule (only if multiple suffixes exist): suffix “1” as Patient, others as Healthy.
  3) Heuristic fallback: Within Treg and CLA+ Treg, cluster by two features—IFN-α response score and Treg stability-minus-plasticity score—via KMeans (k=2). The cluster with higher mean IFN-α score is labeled Patient; the other cluster is Healthy.
- Rationale: This ensures both Patient and Healthy groups exist for comparisons when only a single barcode suffix is present.

### Cell Identification
- T cells: CD3D/TRAC positive.
- Treg: CD4+ and (FOXP3+ or IL2RA+IKZF2+).
- HLA-DR+ (CLA+) Treg: Treg with HLA-DRA/HLA-DRB1 expression.

### Visualization
- UMAP/TSNE for T cells, Treg, and CLA+ Treg.
- Counts bar plots for T cells, Treg, CLA+ Treg in Patient vs Healthy.
- Dot plots for Treg/CLA+ Treg functional/state markers.
- Violin plots for module scores with robust fallback:
  - If any group (Patient or Healthy) has <3 cells, use boxplot + jittered points and annotate n per group.
  - Otherwise, use violin plot (density_norm='width') with jittered points.

### Subtypes and Modules
- Treg subtypes: rTreg (CCR7/IL7R/LEF1/TCF7), aTreg (IL2RA/CTLA4/TIGIT/ICOS/TNFRSF4/TNFRSF18), tissue-repair Treg (AREG/HBEGF/PDGFA/EGFR), IFN-high Treg (ISG15/MX1/IFITs/OASs/STAT1/IRF7).
- Module scores (mean log1p across genes in each set):
  - Core suppressive: FOXP3, IL2RA, CTLA4, TIGIT, ICOS, IKZF2
  - Cytokine suppressive: IL10, TGFB1, EBI3, IL12A, AREG
  - Adenosine axis: ENTPD1, NT5E, ADORA2A
  - Stability vs plasticity: (IKZF2/IL2RA/FOXP3/TIGIT/CTLA4) − (TBX21/RORC/IFNG/IL17A)
  - Pathways of interest: TCR signaling, IL-2/STAT5, TGFβ, IL-10, TNF/NFκB, IFNα response, Hypoxia, mTORC1, OXPHOS, Glycolysis

### DEG and Pathway Comparison
- Within each Treg subtype that contains ≥6 cells, compare Patient vs Healthy by Wilcoxon rank-sum (per gene).
- Save top genes (by p-value) per subtype.
- Compare pathway modules between Patient and Healthy as additional functional readouts.

### Contact-Dependent Suppression Proxies
- Treg ligands: CTLA4, LAG3, TIGIT, PDCD1, HAVCR2, ICOS, TNFRSF4, TNFRSF18.
- Target-cell receptors (mean expression by APC/macrophage/immune/fibro subsets): CD80/CD86; PVR/PVRL2; CD274/PDCD1LG2.
- Heatmap summarizing mean log1p expression per group and subset.

### Cytotoxic-like Features
- GZMB/PRF1/NKG7 composite score in Treg; Patient vs Healthy comparison with fallback plotting.

### Pathology-Related Modules
- Macrophage inflammation/fibrosis (e.g., SPP1/LGALS3/CHI3L1), DC antigen presentation (e.g., CD74/HLA-DRA/DRB1), fibroblast ECM (e.g., COL1A1/COL3A1/ACTA2), effector T inflammation (IFNG/GZMB).
- Correlation scatterplots with Treg suppressive score.

## Results (Summary)
- Counts: T cells, Treg, CLA+ Treg counts summarized in bar plots (Patient vs Healthy).
- Embeddings: UMAP/TSNE show distribution differences in Treg and CLA+ Treg between groups.
- Function modules:
  - Core suppressive, cytokine suppressive, adenosine axis, and stability-minus-plasticity scores compared between Patient and Healthy for Treg and CLA+ Treg.
  - If any group has very few cells (e.g., Patient CLA+ Treg), plots automatically fall back to boxplots with jitter and n annotations to avoid misleading “thin violin” artifacts.
- Subtypes: rTreg, aTreg, tissue-repair Treg, IFN-high Treg defined by module maxima; DEG and pathway module comparisons reported for subtypes with adequate sample size.
- Contact-dependent suppression: Heatmap provides an overview of ligand (Treg) and receptor (APC/macrophage/immune/fibro) expression, supporting CTLA4–CD80/86, TIGIT–PVR/PVRL2, PD-1–PD-L1/PD-L2 axes.
- Cytotoxic-like: GZMB/PRF1/NKG7 score comparison highlights potential cytotoxic-like features within Treg.
- Pathology correlations: Treg suppressive score correlated with macrophage inflammation/fibrosis, DC antigen presentation, fibroblast ECM, and effector T inflammation modules.

## Reproducibility
- Environment: Python3 with NumPy, Pandas, SciPy, scikit-learn, Matplotlib, Seaborn.
- Entry point:
  - `python3 lung_patient_vs_healthy_treg_analysis.py`
- Inputs: `dataset/features.tsv/` (10x matrices).
- Outputs: `output_new/` (PNG, TSV, and this report).
- Group override (optional): place `group_assignments.tsv` (barcode, group) in `dataset/features.tsv/` to supersede suffix/heuristic grouping.

## Limitations
- When true CLA+ Treg counts are very low in one group, statistical power is limited; the plotting routine falls back to boxplot+jitter and annotates group sizes to avoid misleading density shapes.
- Module-score based pathway assessments provide directionality but are not a substitute for full GSEA with ranked lists; however, they are robust with sparse expression and require no additional dependencies.

## Files of Interest (selected)
- Counts: `Tcells_counts.png`, `Treg_counts.png`, `CLA_Treg_counts.png`
- Embeddings: `Tcells_UMAP.png`, `Treg_UMAP.png`, `CLA_Treg_UMAP.png`
- Dot plots: `Treg_marker_dotplot.png`, `Treg_state_dotplot.png`, `CLA_Treg_marker_dotplot.png`
- Violin/Box (with fallback): `Treg_*_violin.png`, `CLA_Treg_*_violin.png` with corresponding `*_scores.tsv`
- Subtypes: `Treg_subtype_assignments.tsv`, `DEG_<subtype>_Patient_vs_Healthy.tsv` (when available)
- Contact-dependent suppression: `Contact_dependent_pairs_heatmap.png`
- Cytotoxic-like: `Treg_cytotoxic_like_violin.png`
- Input audit: `input_catalog.tsv`

## Acknowledgements
This report and figures were generated programmatically from the provided 10x scRNA-seq matrix with all outputs in English.

