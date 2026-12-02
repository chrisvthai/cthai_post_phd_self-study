"""
Test the finer annotation claims from analysis_2 (the 'labels with caveats') by scoring each cell
against curated marker gene sets.

Primary resource: PanglaoDB cell type markers
	Franzén et al. 2019, Database, https://doi.org/10.1093/database/baz046
	accessed through decoupler (Badia-i-Mompel et al. 2022, Bioinformatics Advances,
	https://doi.org/10.1093/bioadv/vbac016)
Secondary resource (for T cell subsets, which PanglaoDB resolves poorly): Azimuth human PBMC reference
	"celltype.l2" marker lists, built from the CITE-seq atlas in Hao et al. 2021, Cell,
	https://doi.org/10.1016/j.cell.2021.04.048 ; marker lists copied from
	https://azimuth.hubmapconsortium.org/references/#Human%20-%20PBMC (accessed 2026-12-02)

Claims tested:
	Cluster 0: CD4 T cells are a naive + memory mix
	Cluster 4: mostly CD8 T cells, possibly with some cytotoxic CD4 T cells
	Cluster 3: NK cells rather than cytotoxic T cells
	Cluster 1: mostly naive B cells
	Cluster 6: mostly cDC2, with a few plasmacytoid DCs
	Cluster 7: platelets
	Cluster 0: high ribosomal protein transcript fraction, consistent with naive/central memory CD4 T cells

Outputs (written to ./analysis_3_output/):
	pbmc3k_marker_set_scores.xlsx  - mean scores per cluster and per-claim comparisons
	pbmc3k_panglaodb_matrixplot.pdf, pbmc3k_azimuth_matrixplot.pdf - mean score per cluster heatmaps
	pbmc3k_scored.h5ad             - annotated AnnData with per-cell scores in .obsm
"""

from pathlib import Path

import decoupler as dc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu

# Set up input/output locations
project_dir = Path(__file__).resolve().parent
input_path = project_dir / "analysis_2_output" / "pbmc3k_annotated.h5ad"
out_dir = project_dir / "analysis_3_output"
out_dir.mkdir(exist_ok=True)

# Load the annotated AnnData from analysis_2
adata = sc.read_h5ad(input_path)
adata.obs["cluster_label"] = (adata.obs["leiden"].astype(str) + ": " + adata.obs["cell_type"].astype(str)).astype("category")

# Download PanglaoDB markers and keep human-annotated markers for the immune cell types relevant to the claims.
# We use all human markers (not only 'canonical_marker' ones), because the canonical subset is too small
# for T cell states: 'T cells naive' has 0 canonical genes and 'T memory cells' only 3.
panglao_cell_types = [
	"T cells naive", "T memory cells", "T helper cells", "T cytotoxic cells",
	"NK cells", "Natural killer T cells", "Gamma delta T cells",
	"B cells naive", "B cells memory",
	"Dendritic cells", "Plasmacytoid dendritic cells",
	"Platelets", "Megakaryocytes",
]
panglao = dc.op.resource("PanglaoDB", organism="human")
panglao = panglao[panglao["human"].astype(bool) & panglao["cell_type"].isin(panglao_cell_types)]
panglao_net = (
	panglao[["cell_type", "genesymbol"]]
	.rename(columns={"cell_type": "source", "genesymbol": "target"})
	.drop_duplicates()
	.assign(weight=1.0)
)

# Azimuth PBMC celltype.l2 marker lists (top 10 genes per type, verbatim from the Azimuth reference page)
azimuth_markers = {
	"CD4 Naive": ["TCF7", "CD4", "CCR7", "IL7R", "FHIT", "LEF1", "MAL", "NOSIP", "LDHB", "PIK3IP1"],
	"CD4 TCM": ["IL7R", "TMSB10", "CD4", "ITGB1", "LTB", "TRAC", "AQP3", "LDHB", "IL32", "MAL"],
	"CD4 TEM": ["IL7R", "CCL5", "FYB1", "GZMK", "IL32", "GZMA", "KLRB1", "TRAC", "LTB", "AQP3"],
	"CD4 CTL": ["GZMH", "CD4", "FGFBP2", "ITGB1", "GZMA", "CST7", "GNLY", "B2M", "IL32", "NKG7"],
	"CD8 TEM": ["CCL5", "GZMH", "CD8A", "TRAC", "KLRD1", "NKG7", "GZMK", "CST7", "CD8B", "TRGC2"],
	"NK": ["GNLY", "TYROBP", "NKG7", "FCER1G", "GZMB", "TRDC", "PRF1", "FGFBP2", "SPON2", "KLRF1"],
	"B naive": ["IGHM", "IGHD", "CD79A", "IL4R", "MS4A1", "CXCR4", "BTG1", "TCL1A", "CD79B", "YBX3"],
	"cDC2": ["FCER1A", "HLA-DQA1", "CLEC10A", "CD1C", "ENHO", "PLD4", "GSN", "SLC38A1", "NDRG2", "AFF3"],
	"pDC": ["ITM2C", "PLD4", "SERPINF1", "LILRA4", "IL3RA", "TPM2", "MZB1", "SPIB", "IRF4", "SMPD3"],
	"Platelet": ["PPBP", "PF4", "NRGN", "GNG11", "CAVIN2", "TUBB1", "CLU", "HIST1H2AC", "RGS18", "GP9"],
}
azimuth_net = pd.DataFrame(
	[(cell_type, gene, 1.0) for cell_type, genes in azimuth_markers.items() for gene in genes],
	columns=["source", "target", "weight"],
)

# Record how many genes of each set are actually measured in this dataset (sets shrink after QC filtering)
measured_genes = set(adata.raw.var_names)
set_sizes = pd.concat([
	net.groupby("source")["target"].agg(
		genes_in_set="size",
		genes_measured=lambda targets: sum(gene in measured_genes for gene in targets),
	).assign(resource=name)
	for name, net in [("PanglaoDB", panglao_net), ("Azimuth", azimuth_net)]
]).reset_index().rename(columns={"source": "cell_type"})
print(set_sizes.to_string(index=False))

# Score every cell against each marker set with a univariate linear model (ULM) on log-normalized expression (.raw).
# ULM regresses each cell's expression on gene-set membership; the score is the t-value (positive = set is enriched).
# tmin=3 keeps small sets such as PanglaoDB 'T cells naive' (4 genes) and Azimuth lists with unmeasured genes.
score_keys = {}
for resource_name, net in [("panglaodb", panglao_net), ("azimuth", azimuth_net)]:
	dc.mt.ulm(data=adata, net=net, raw=True, tmin=3)
	adata.obsm[f"{resource_name}_ulm_score"] = adata.obsm.pop("score_ulm")
	adata.obsm[f"{resource_name}_ulm_padj"] = adata.obsm.pop("padj_ulm")
	score_keys[resource_name] = f"{resource_name}_ulm_score"

# Summarize the mean score of every marker set within every cluster
mean_scores = {
	resource_name: adata.obsm[key].groupby(adata.obs["cluster_label"], observed=True).mean().T.round(2)
	for resource_name, key in score_keys.items()
}

# Define each claim as: the cluster it concerns, plus the competing marker sets to compare within that cluster
claims = [
	("Cluster 0 naive vs memory CD4 T", "0", "panglaodb", ["T cells naive", "T memory cells"]),
	("Cluster 0 naive vs memory CD4 T", "0", "azimuth", ["CD4 Naive", "CD4 TCM", "CD4 TEM"]),
	("Cluster 4 CD8 vs CD4 cytotoxic T", "4", "panglaodb", ["T cytotoxic cells", "T helper cells", "Natural killer T cells", "Gamma delta T cells"]),
	("Cluster 4 CD8 vs CD4 cytotoxic T", "4", "azimuth", ["CD8 TEM", "CD4 TEM", "CD4 CTL", "NK"]),
	("Cluster 3 NK vs cytotoxic T", "3", "panglaodb", ["NK cells", "T cytotoxic cells", "Natural killer T cells", "Gamma delta T cells"]),
	("Cluster 3 NK vs cytotoxic T", "3", "azimuth", ["NK", "CD8 TEM", "CD4 CTL"]),
	("Cluster 1 naive vs memory B", "1", "panglaodb", ["B cells naive", "B cells memory"]),
	("Cluster 6 cDC vs pDC", "6", "panglaodb", ["Dendritic cells", "Plasmacytoid dendritic cells"]),
	("Cluster 6 cDC vs pDC", "6", "azimuth", ["cDC2", "pDC"]),
	("Cluster 7 platelets vs megakaryocytes", "7", "panglaodb", ["Platelets", "Megakaryocytes"]),
]

# For each claim, report (a) mean score of each competing set in the cluster and in all other cells, and
# (b) the % of the cluster's cells whose highest-scoring set (among the competitors) is that set.
# Before picking the best set per cell, each set's scores are z-scored across all cells, because sets containing
# broadly expressed genes (e.g. LTB, LDHB in Azimuth 'CD4 TCM') have higher baseline scores in every cell.
claim_rows = []
for claim_name, cluster, resource_name, competing_sets in claims:
	scores = adata.obsm[score_keys[resource_name]]
	competing_sets = [name for name in competing_sets if name in scores.columns]
	in_cluster = (adata.obs["leiden"].astype(str) == cluster).to_numpy()
	standardized_scores = (scores - scores.mean()) / scores.std()
	best_set_per_cell = standardized_scores.loc[in_cluster, competing_sets].idxmax(axis=1)
	for set_name in competing_sets:
		claim_rows.append({
			"claim": claim_name,
			"resource": resource_name,
			"cluster": cluster,
			"marker_set": set_name,
			"mean_score_in_cluster": round(scores.loc[in_cluster, set_name].mean(), 2),
			"mean_score_other_cells": round(scores.loc[~in_cluster, set_name].mean(), 2),
			"percent_cells_best_match": round((best_set_per_cell == set_name).mean() * 100, 1),
			"n_cells_best_match": int((best_set_per_cell == set_name).sum()),
		})
claim_table = pd.DataFrame(claim_rows)
print(claim_table.to_string(index=False))

# Ribosomal protein (RP) transcript check for the cluster 0 naive/central-memory claim.
# Ricciardi et al. 2018 (Cell Metab, https://doi.org/10.1016/j.cmet.2018.08.009) report, from bulk RNA-seq of sorted
# human CD4+ subsets, the highest ribosomal mRNA levels in naive and central memory CD4+ T cells and low levels in
# glycolytic effector subsets. Here we compute each cell's % of raw UMI counts from RPL/RPS genes (RP[SL] followed by a
# digit; excludes RPLP0-2 and 'RP11-' lncRNAs) and compare clusters and the Azimuth best-match T cell subsets.
raw_counts = sc.read_h5ad(project_dir / "data" / "pbmc3k_raw.h5ad")
raw_counts.var_names_make_unique()
raw_counts = raw_counts[adata.obs_names]
is_ribosomal_gene = raw_counts.var_names.str.match(r"^RP[SL]\d")
adata.obs["percent_ribosomal"] = (
	np.asarray(raw_counts.X[:, is_ribosomal_gene].sum(axis=1)).ravel()
	/ np.asarray(raw_counts.X.sum(axis=1)).ravel() * 100
)
ribosomal_by_cluster = (
	adata.obs.groupby("cluster_label", observed=True)["percent_ribosomal"]
	.agg(n_cells="count", mean="mean", median="median").round(1).reset_index()
)
azimuth_standardized = (adata.obsm["azimuth_ulm_score"] - adata.obsm["azimuth_ulm_score"].mean()) / adata.obsm["azimuth_ulm_score"].std()
ribosomal_by_t_subset = []
for cluster, competing_sets in [("0", ["CD4 Naive", "CD4 TCM", "CD4 TEM"]), ("4", ["CD8 TEM", "CD4 TEM", "CD4 CTL"])]:
	in_cluster = (adata.obs["leiden"].astype(str) == cluster).to_numpy()
	best_set_per_cell = azimuth_standardized.loc[in_cluster, competing_sets].idxmax(axis=1)
	subset_summary = adata.obs.loc[in_cluster, "percent_ribosomal"].groupby(best_set_per_cell.to_numpy()).agg(
		n_cells="count", mean="mean", median="median").round(1)
	ribosomal_by_t_subset.append(subset_summary.rename_axis("azimuth_best_match").reset_index().assign(cluster=cluster))
ribosomal_by_t_subset = pd.concat(ribosomal_by_t_subset, ignore_index=True)
# Two-sided Mann-Whitney U test: % ribosomal in cluster 0 (naive/TCM-like CD4) vs cluster 4 (effector memory T)
ribosomal_test = mannwhitneyu(
	adata.obs.loc[adata.obs["leiden"] == "0", "percent_ribosomal"].astype(np.float64),
	adata.obs.loc[adata.obs["leiden"] == "4", "percent_ribosomal"].astype(np.float64),
)
print(ribosomal_by_cluster.to_string(index=False))
print(ribosomal_by_t_subset.to_string(index=False))
print(f"Mann-Whitney U, cluster 0 vs 4: U={ribosomal_test.statistic:.0f}, p={ribosomal_test.pvalue:.2e}")

# Plot mean scores per cluster as heatmaps (z-scored per marker set for readability)
for resource_name, key in score_keys.items():
	score_adata = dc.pp.get_obsm(adata, key=key)
	matrix_plot = sc.pl.matrixplot(
		score_adata,
		var_names=score_adata.var_names,
		groupby="cluster_label",
		standard_scale="var",
		colorbar_title="Mean ULM score\n(scaled per set)",
		cmap="viridis",
		show=False,
		return_fig=True,
	)
	matrix_plot.savefig(out_dir / f"pbmc3k_{resource_name}_matrixplot.pdf", bbox_inches="tight")
	plt.close("all")

# Write all tables to Excel
with pd.ExcelWriter(out_dir / "pbmc3k_marker_set_scores.xlsx", engine="openpyxl") as excel_writer:
	claim_table.to_excel(excel_writer, sheet_name="claims", index=False)
	mean_scores["panglaodb"].to_excel(excel_writer, sheet_name="panglaodb_mean_by_cluster")
	mean_scores["azimuth"].to_excel(excel_writer, sheet_name="azimuth_mean_by_cluster")
	set_sizes.to_excel(excel_writer, sheet_name="marker_set_sizes", index=False)
	ribosomal_by_cluster.to_excel(excel_writer, sheet_name="ribosomal_by_cluster", index=False)
	ribosomal_by_t_subset.to_excel(excel_writer, sheet_name="ribosomal_by_T_subset", index=False)
	panglao_net.to_excel(excel_writer, sheet_name="panglaodb_genes_used", index=False)
	azimuth_net.to_excel(excel_writer, sheet_name="azimuth_genes_used", index=False)

# Save the AnnData with per-cell scores
adata.write_h5ad(out_dir / "pbmc3k_scored.h5ad", compression="gzip")
print(f"\nOutputs written to {out_dir}")
