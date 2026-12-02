"""
Annotate the Leiden clusters from analysis_1 with cell type labels, based on each cluster's
top differentially expressed genes and canonical PBMC marker genes.

Inputs:
	analysis_1_output/pbmc3k_processed.h5ad

Outputs (written to ./analysis_2_output/):
	1. pbmc3k_annotated.h5ad                  - AnnData with a 'cell_type' column in .obs
	2. pbmc3k_umap_cell_types.pdf             - UMAP coloured by cell type label
	3. pbmc3k_marker_dotplot.pdf              - dot plot of the canonical markers supporting each label
	4. pbmc3k_cluster_annotations.xlsx        - cluster -> label table with supporting genes, rationale and sources

Sources for marker genes (each was checked on 2026-12-02 for the specific claim it supports):
	[SEURAT]   Seurat PBMC 3k guided clustering tutorial, "Assigning cell type identity to clusters":
	           https://satijalab.org/seurat/articles/pbmc3k_tutorial
	           IL7R+CCR7 -> naive CD4 T; IL7R+S100A4 -> memory CD4 T; CD14+LYZ -> CD14+ mono; MS4A1 -> B;
	           CD8A -> CD8 T; FCGR3A+MS4A7 -> FCGR3A+ mono; GNLY+NKG7 -> NK; FCER1A+CST3 -> DC; PPBP -> platelet
	[SCANPY]   Scanpy PBMC 3k legacy tutorial (same marker table, but one 'CD4 T' cluster and the PPBP cluster
	           labelled 'Megakaryocytes'): https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering-2017.html
	[AZIMUTH]  Azimuth human PBMC reference, celltype.l2 marker lists, built from the CITE-seq atlas of
	           Hao et al. 2021, Cell, https://doi.org/10.1016/j.cell.2021.04.048
	           marker lists: https://azimuth.hubmapconsortium.org/references/#Human%20-%20PBMC
	[SALLUSTO] Sallusto et al. 1999, Nature - CCR7 separates central memory (CCR7+) from effector memory (CCR7-)
	           T cells: https://doi.org/10.1038/44385
	[VILLANI]  Villani et al. 2017, Science - CD1C, CLEC10A, FCER1A mark CD1C+ DCs (DC2/DC3); IL3RA among pDC
	           markers: https://doi.org/10.1126/science.aah4573
	[ZIEGLER]  Ziegler-Heitbrock et al. 2010, Blood - IUIS nomenclature of classical (CD14++) and non-classical
	           (CD16++) monocytes: https://doi.org/10.1182/blood-2010-02-258558
	[YANG]     Yang et al. 2019, Nat Commun - CD56bright NK: IL7R, SELL, KLRC1, GZMK, XCL1/2 high, FCGR3A low;
	           mature NK: PRF1, GZMA, GZMB, GZMH highest: https://doi.org/10.1038/s41467-019-11947-7
	[STEWART]  Stewart et al. 2021, Front Immunol - TCL1A present in naive B cells (higher in transitional),
	           lost on progression to memory: https://doi.org/10.3389/fimmu.2021.602539
	[PATIL]    Patil et al. 2018, Sci Immunol - CD4 cytotoxic T cells express GZMB, GZMH, PRF1, GNLY, NKG7, FGFBP2:
	           https://doi.org/10.1126/sciimmunol.aan8664
	[RICCIARDI] Ricciardi et al. 2018, Cell Metab - bulk RNA-seq of sorted human CD4+ subsets: naive and central memory
	           CD4+ T cells have the highest ribosomal mRNA levels; glycolytic effector subsets are low. Naive cells' ribosomes
	           are largely translationally inactive (high 80S peak), i.e. the machinery is "poised" rather than active:
	           https://doi.org/10.1016/j.cmet.2018.08.009 (PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6773601/)
	[ANALYSIS3] Marker-set scoring against PanglaoDB (Franzén et al. 2019, https://doi.org/10.1093/database/baz046)
	           and Azimuth lists: see analysis_3_panglaodb_scoring.py and analysis_3_output/

Genes cited in the tables below that were NOT matched to a source in this session are flagged "[unsourced]".
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

# Set up input/output locations
project_dir = Path(__file__).resolve().parent
input_path = project_dir / "analysis_1_output" / "pbmc3k_processed.h5ad"
out_dir = project_dir / "analysis_2_output"
out_dir.mkdir(exist_ok=True)

# Load the clustered AnnData from analysis_1
adata = sc.read_h5ad(input_path)

# Define the cluster -> cell type mapping, with key marker genes, the reasoning behind each label, and its sources.
# Percentages refer to cells in the cluster with any detected expression (computed from this dataset).
cluster_annotations = pd.DataFrame([
	{
		"cluster": "0",
		"cell_type": "CD4+ T cells",
		"key_markers": "IL7R, CCR7, LEF1, TCF7, LDHB, LTB, ribosomal protein genes (RPL/RPS); CD3D/CD3E [unsourced]",
		"rationale": "IL7R (66%) with CCR7 (37%) matches the naive CD4 T label in the Seurat tutorial [SEURAT]; TCF7, CCR7, "
			"LEF1, LDHB are Azimuth 'CD4 Naive' markers and IL7R, LTB, LDHB are Azimuth 'CD4 TCM' markers [AZIMUTH]. "
			"CD8A/CD8B and cytotoxic genes are low. The CD4 transcript is detected in only ~10% of cells, so CD4 identity "
			"rests on the absence of CD8 and on the IL7R/CCR7 pattern. Scoring [ANALYSIS3]: cluster 0 is enriched for both "
			"Azimuth CD4 Naive (best match for 47% of cells) and CD4 TCM (41%), with fewer CD4 TEM-like cells (12%), "
			"supporting a naive + central memory mix. PanglaoDB cannot resolve this: its 'T memory cells' set contains "
			"naive markers (CCR7, LEF1, TCF7, SELL). The many RPL/RPS genes at the top of the DE list fit the high ribosomal "
			"mRNA levels reported for naive and central memory CD4+ T cells versus effector subsets [RICCIARDI]; in this "
			"dataset RP genes make up a median 40.9% of UMIs in cluster 0 vs 31.5% in the effector-memory T cluster 4, and "
			"within cluster 0 follow naive (42.3%) > TCM (40.3%) > TEM-like (37.5%) [ANALYSIS3]. Caveats: B cells are almost "
			"as high (37.9%), so RP content is supportive context, not a CD4-specific marker; scRNA-seq RP fractions are also "
			"influenced by cell size/RNA content.",
		"sources": "SEURAT; SCANPY; AZIMUTH; SALLUSTO; RICCIARDI; ANALYSIS3",
	},
	{
		"cluster": "1",
		"cell_type": "B cells",
		"key_markers": "MS4A1, CD79A, CD79B, TCL1A, BANK1, HLA class II",
		"rationale": "MS4A1 (86%) is the B cell marker in both tutorials [SEURAT][SCANPY]; MS4A1, CD79A, CD79B and TCL1A are "
			"Azimuth 'B naive' markers [AZIMUTH]. TCL1A is present in naive B cells and lost in memory B cells [STEWART], "
			"suggesting mostly naive B cells. Scoring [ANALYSIS3]: PanglaoDB 'B cells naive' scores higher than 'B cells memory' "
			"in the cluster (mean 10.2 vs 6.8; best match for 61% vs 39% of cells), but the two PanglaoDB sets share many genes, "
			"so the naive/memory split is weakly supported.",
		"sources": "SEURAT; SCANPY; AZIMUTH; STEWART; ANALYSIS3",
	},
	{
		"cluster": "2",
		"cell_type": "FCGR3A+ (CD16+) monocytes",
		"key_markers": "FCGR3A, MS4A7, LST1, AIF1, IFITM3",
		"rationale": "FCGR3A (94%) with MS4A7 (77%) is the FCGR3A+ monocyte definition in both tutorials [SEURAT][SCANPY]; "
			"FCGR3A, MS4A7, LST1, AIF1, IFITM3 are Azimuth 'CD16 Mono' markers [AZIMUTH]. CD14 is low, matching the "
			"non-classical (CD16++) monocyte subset [ZIEGLER]. NK cells also express FCGR3A, but GNLY/NKG7 are low here.",
		"sources": "SEURAT; SCANPY; AZIMUTH; ZIEGLER",
	},
	{
		"cluster": "3",
		"cell_type": "NK cells",
		"key_markers": "GNLY, NKG7, GZMB, PRF1, FGFBP2, SPON2, KLRD1",
		"rationale": "GNLY and NKG7 (94-100%) define NK cells in both tutorials [SEURAT][SCANPY]; GNLY, NKG7, GZMB, PRF1, "
			"FGFBP2, SPON2 are Azimuth 'NK' (CD56-dim) markers and KLRD1 an Azimuth level-1 NK marker [AZIMUTH]. "
			"High PRF1/GZMA/GZMB/GZMH and high FCGR3A match the mature CD56-dim profile rather than CD56-bright "
			"(GZMK, XCL1, SELL high; FCGR3A low) [YANG]. CD3D is detected in only 13% of cells. Scoring [ANALYSIS3]: "
			"Azimuth 'NK' is the best match for 79% of cells, CD8 TEM for 2.5%. PanglaoDB 'Gamma delta T cells' also scores "
			"high, but that set is mostly cytotoxicity and cell-cycle genes and does not discriminate NK from gamma-delta T cells.",
		"sources": "SEURAT; SCANPY; AZIMUTH; YANG; ANALYSIS3",
	},
	{
		"cluster": "4",
		"cell_type": "CD8+ T cells",
		"key_markers": "CD8A, CD8B, CCL5, GZMK, GZMH, NKG7, CST7; CD3D [unsourced]",
		"rationale": "CD8A is the CD8 T marker in both tutorials [SEURAT][SCANPY]; CCL5, GZMH, CD8A, NKG7, GZMK, CST7, CD8B "
			"are Azimuth 'CD8 TEM' markers [AZIMUTH]. CAVEAT - likely mixed: only 48% of cells have detectable CD8A, and "
			"CCL5, GZMK, IL32 and GZMA are also Azimuth 'CD4 TEM' markers. Scoring [ANALYSIS3]: 47% of cells best match "
			"CD8 TEM (73% CD8A-detected), 36% best match CD4 TEM (only 29% CD8A-detected, 84% IL7R, 83% GZMK) and 14% CD4 "
			"CTL. A label such as 'CD8+ and CD4+ effector memory T cells' may be more accurate. PanglaoDB T cell sets are "
			"too small or non-specific to resolve this (e.g. 'T cytotoxic cells' has 8 genes).",
		"sources": "SEURAT; SCANPY; AZIMUTH; PATIL; ANALYSIS3",
	},
	{
		"cluster": "5",
		"cell_type": "CD14+ monocytes",
		"key_markers": "CD14, LYZ, S100A8, S100A9, FCN1",
		"rationale": "CD14 with LYZ is the CD14+ monocyte definition in both tutorials [SEURAT][SCANPY]; S100A9, S100A8, LYZ, "
			"CD14 and FCN1 are Azimuth 'CD14 Mono' markers [AZIMUTH]. FCGR3A is low, consistent with classical monocytes "
			"[ZIEGLER].",
		"sources": "SEURAT; SCANPY; AZIMUTH; ZIEGLER",
	},
	{
		"cluster": "6",
		"cell_type": "Dendritic cells",
		"key_markers": "FCER1A, CST3, CLEC10A, CD1C, HLA-DQA1",
		"rationale": "FCER1A (83%) with CST3 defines DCs in both tutorials [SEURAT][SCANPY]; CD1C, CLEC10A and FCER1A mark "
			"CD1C+ DCs (DC2/DC3) [VILLANI] and are Azimuth 'cDC2' markers [AZIMUTH]. Scoring [ANALYSIS3]: 31/36 cells best "
			"match Azimuth cDC2; 5 cells best match Azimuth pDC and express pDC markers (LILRA4, MZB1, SERPINF1, IL3RA) "
			"[AZIMUTH][VILLANI] while lacking CD1C/CLEC10A, so the cluster is mostly cDC2 with ~5 plasmacytoid DCs.",
		"sources": "SEURAT; SCANPY; VILLANI; AZIMUTH; ANALYSIS3",
	},
	{
		"cluster": "7",
		"cell_type": "Platelets",
		"key_markers": "PPBP, PF4, GNG11, NRGN, TUBB1, RGS18, GP9",
		"rationale": "PPBP (100%) marks this cluster in both tutorials, labelled 'Platelet' [SEURAT] or 'Megakaryocytes' "
			"[SCANPY]; PPBP, PF4, NRGN, GNG11, TUBB1, RGS18, GP9 are Azimuth 'Platelet' markers [AZIMUTH]. Scoring "
			"[ANALYSIS3]: all 13 cells score higher for PanglaoDB 'Platelets' (mean 23.4) than 'Megakaryocytes' (9.0).",
		"sources": "SEURAT; SCANPY; AZIMUTH; ANALYSIS3",
	},
])

# Add the number of cells in each cluster to the annotation table
cluster_sizes = adata.obs["leiden"].value_counts()
cluster_annotations.insert(2, "n_cells", cluster_annotations["cluster"].map(cluster_sizes).astype(int))

# Map the labels onto each cell, keeping a fixed category order (lymphoid, then myeloid, then platelets)
cell_type_order = [
	"CD4+ T cells", "CD8+ T cells", "NK cells", "B cells",
	"CD14+ monocytes", "FCGR3A+ (CD16+) monocytes", "Dendritic cells", "Platelets",
]
cluster_to_cell_type = dict(zip(cluster_annotations["cluster"], cluster_annotations["cell_type"]))
adata.obs["cell_type"] = pd.Categorical(
	adata.obs["leiden"].astype(str).map(cluster_to_cell_type),
	categories=cell_type_order,
)
assert adata.obs["cell_type"].notna().all(), "Some clusters were not annotated"

# Plot the UMAP coloured by cell type label
umap_figure = sc.pl.umap(
	adata,
	color="cell_type",
	title="3k PBMCs - annotated cell types",
	frameon=False,
	show=False,
	return_fig=True,
)
umap_figure.savefig(out_dir / "pbmc3k_umap_cell_types.pdf", bbox_inches="tight")
plt.close(umap_figure)

# Dot plot of the canonical markers used to justify each label (dot size = % expressing, colour = mean expression).
# Groupings follow the sources above: tutorial markers [SEURAT][SCANPY] plus Azimuth l2 markers [AZIMUTH].
marker_genes_by_cell_type = {
	"T cells": ["CD3D", "CD3E"],                  # [unsourced] pan-T markers
	"CD4+ T": ["IL7R", "CCR7", "LEF1"],           # [SEURAT] IL7R, CCR7; [AZIMUTH] CD4 Naive: CCR7, LEF1
	"CD8+ T": ["CD8A", "CD8B", "GZMK"],           # [SEURAT] CD8A; [AZIMUTH] CD8 TEM: CD8A, CD8B, GZMK
	"NK": ["GNLY", "NKG7", "GZMB", "KLRD1"],      # [SEURAT] GNLY, NKG7; [AZIMUTH] NK: GZMB; NK level 1: KLRD1
	"B": ["MS4A1", "CD79A"],                      # [SEURAT] MS4A1; [AZIMUTH] B naive: CD79A
	"CD14+ mono": ["CD14", "LYZ", "S100A8"],      # [SEURAT] CD14, LYZ; [AZIMUTH] CD14 Mono: S100A8
	"FCGR3A+ mono": ["FCGR3A", "MS4A7"],          # [SEURAT]
	"DC": ["FCER1A", "CLEC10A", "CD1C"],          # [SEURAT] FCER1A; [VILLANI][AZIMUTH] cDC2: CLEC10A, CD1C
	"Platelets": ["PPBP", "PF4"],                 # [SEURAT] PPBP; [AZIMUTH] Platelet: PF4
}
dotplot = sc.pl.dotplot(
	adata,
	var_names=marker_genes_by_cell_type,
	groupby="cell_type",
	use_raw=True,
	standard_scale="var",
	show=False,
	return_fig=True,
)
dotplot.savefig(out_dir / "pbmc3k_marker_dotplot.pdf", bbox_inches="tight")
plt.close("all")

# Build a reference table so each source key in the annotation table resolves to a URL
references = pd.DataFrame([
	("SEURAT", "Seurat PBMC 3k guided clustering tutorial", "https://satijalab.org/seurat/articles/pbmc3k_tutorial"),
	("SCANPY", "Scanpy PBMC 3k legacy tutorial", "https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering-2017.html"),
	("AZIMUTH", "Azimuth human PBMC reference marker lists (Hao et al. 2021, Cell)", "https://azimuth.hubmapconsortium.org/references/#Human%20-%20PBMC ; https://doi.org/10.1016/j.cell.2021.04.048"),
	("SALLUSTO", "Sallusto et al. 1999, Nature", "https://doi.org/10.1038/44385"),
	("VILLANI", "Villani et al. 2017, Science", "https://doi.org/10.1126/science.aah4573"),
	("ZIEGLER", "Ziegler-Heitbrock et al. 2010, Blood", "https://doi.org/10.1182/blood-2010-02-258558"),
	("YANG", "Yang et al. 2019, Nature Communications", "https://doi.org/10.1038/s41467-019-11947-7"),
	("STEWART", "Stewart et al. 2021, Frontiers in Immunology", "https://doi.org/10.3389/fimmu.2021.602539"),
	("PATIL", "Patil et al. 2018, Science Immunology", "https://doi.org/10.1126/sciimmunol.aan8664"),
	("RICCIARDI", "Ricciardi et al. 2018, Cell Metabolism", "https://doi.org/10.1016/j.cmet.2018.08.009 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6773601/"),
	("ANALYSIS3", "PanglaoDB / Azimuth marker-set scoring in this project (PanglaoDB: Franzén et al. 2019, Database)", "analysis_3_panglaodb_scoring.py ; https://doi.org/10.1093/database/baz046"),
], columns=["key", "source", "link"])

# Write the annotation table (with rationale and sources) to Excel
with pd.ExcelWriter(out_dir / "pbmc3k_cluster_annotations.xlsx", engine="openpyxl") as excel_writer:
	cluster_annotations.to_excel(excel_writer, sheet_name="annotations", index=False)
	references.to_excel(excel_writer, sheet_name="references", index=False)

# Save the annotated AnnData
adata.write_h5ad(out_dir / "pbmc3k_annotated.h5ad", compression="gzip")

# Print a summary
print(cluster_annotations[["cluster", "cell_type", "n_cells"]].to_string(index=False))
print(f"\nOutputs written to {out_dir}")
