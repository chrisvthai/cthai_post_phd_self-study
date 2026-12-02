"""
Standard scRNA-seq workflow on the 10x Genomics 3k PBMC dataset:
QC -> normalization -> feature selection -> scaling -> PCA -> neighbors -> UMAP
-> Leiden clustering -> differential expression (each cluster vs. rest).

Outputs (written to ./analysis_1_output/):
	1. pbmc3k_processed.h5ad              - the finished AnnData
	2. pbmc3k_umap_leiden_clusters.pdf    - UMAP coloured by cluster
	3. pbmc3k_top50_DE_genes_per_cluster.xlsx - top 50 DE genes per cluster
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

# Set up output locations and plotting/verbosity settings
project_directory = Path(__file__).resolve().parent
output_directory = project_directory / "analysis_1_output"
output_directory.mkdir(exist_ok=True)
sc.settings.datadir = project_directory / "data"
sc.settings.verbosity = 2
random_seed = 0

# Load the raw (unprocessed) counts for the 3k PBMC dataset
adata = sc.datasets.pbmc3k()
adata.var_names_make_unique()
print(f"Loaded raw data: {adata.n_obs} cells x {adata.n_vars} genes")

# Basic filtering: drop cells with very few detected genes and genes detected in very few cells
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)

# Compute QC metrics, flagging mitochondrial genes (prefix "MT-") to measure the mitochondrial read fraction
adata.var["mitochondrial"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mitochondrial"], percent_top=None, log1p=False, inplace=True)

# Remove likely doublets/multiplets (too many genes) and damaged/dying cells (high mitochondrial fraction)
maximum_genes_per_cell = 2500
maximum_percent_mitochondrial = 5
adata = adata[
	(adata.obs["n_genes_by_counts"] < maximum_genes_per_cell)
	& (adata.obs["pct_counts_mitochondrial"] < maximum_percent_mitochondrial)
].copy()
print(f"After QC filtering: {adata.n_obs} cells x {adata.n_vars} genes")

# Keep a copy of the raw counts in a layer so they are preserved in the final object
adata.layers["counts"] = adata.X.copy()

# Normalize each cell to 10,000 total counts and log-transform
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# Store the log-normalized expression of all genes in .raw (used later for differential expression)
adata.raw = adata.copy()

# Identify highly variable genes to focus the dimensionality reduction on informative features
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
print(f"Highly variable genes: {adata.var['highly_variable'].sum()}")

# Subset to highly variable genes for downstream dimensionality reduction
adata = adata[:, adata.var["highly_variable"]].copy()

# Regress out technical effects (library size and mitochondrial fraction), then scale each gene to unit variance (clipped at 10)
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mitochondrial"])
sc.pp.scale(adata, max_value=10)

# Principal component analysis
sc.tl.pca(adata, n_comps=50, svd_solver="arpack", random_state=random_seed)

# Build the k-nearest-neighbour graph of cells in PCA space
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40, random_state=random_seed)

# Compute the 2D UMAP embedding for visualization
sc.tl.umap(adata, random_state=random_seed)

# Cluster cells with the Leiden community detection algorithm
sc.tl.leiden(
	adata,
	resolution=0.9,
	flavor="igraph",
	n_iterations=2,
	directed=False,
	random_state=random_seed,
	key_added="leiden",
)
cluster_sizes = adata.obs["leiden"].value_counts().sort_index()
print(f"Leiden clusters found: {len(cluster_sizes)}")
print(cluster_sizes.to_string())

# Plot the UMAP coloured by cluster and save as PDF
umap_figure = sc.pl.umap(
	adata,
	color="leiden",
	legend_loc="on data",
	legend_fontoutline=2,
	title="3k PBMCs - Leiden clusters",
	frameon=False,
	show=False,
	return_fig=True,
)
umap_figure.savefig(output_directory / "pbmc3k_umap_leiden_clusters.pdf", bbox_inches="tight")
plt.close(umap_figure)

# Differential expression: each cluster vs. all other cells, Wilcoxon rank-sum test on log-normalized .raw data,
# recording the fraction of cells expressing each gene (pts=True) and Benjamini-Hochberg adjusted p-values
sc.tl.rank_genes_groups(
	adata,
	groupby="leiden",
	method="wilcoxon",
	use_raw=True,
	pts=True,
	corr_method="benjamini-hochberg",
	key_added="rank_genes_groups",
)

# Collect the top 50 genes per cluster (ranked by Wilcoxon score) into a tidy table
number_of_top_genes = 50
cluster_names = adata.obs["leiden"].cat.categories
per_cluster_tables = {}
for cluster_name in cluster_names:
	cluster_table = sc.get.rank_genes_groups_df(adata, group=cluster_name, key="rank_genes_groups")
	cluster_table = cluster_table.head(number_of_top_genes).copy()
	cluster_table.insert(0, "cluster", cluster_name)
	cluster_table.insert(1, "rank", range(1, len(cluster_table) + 1))
	# Convert expressing-cell fractions to percentages
	cluster_table["percent_cells_expressing_in_cluster"] = cluster_table.pop("pct_nz_group") * 100
	cluster_table["percent_cells_expressing_in_rest"] = cluster_table.pop("pct_nz_reference") * 100
	cluster_table = cluster_table.rename(columns={
		"names": "gene",
		"scores": "wilcoxon_score",
		"logfoldchanges": "log2_fold_change",
		"pvals": "p_value",
		"pvals_adj": "adjusted_p_value_BH",
	})
	per_cluster_tables[cluster_name] = cluster_table
all_clusters_table = pd.concat(per_cluster_tables.values(), ignore_index=True)

# Write the DE results to Excel: one combined sheet plus one sheet per cluster
excel_path = output_directory / "pbmc3k_top50_DE_genes_per_cluster.xlsx"
with pd.ExcelWriter(excel_path, engine="openpyxl") as excel_writer:
	all_clusters_table.to_excel(excel_writer, sheet_name="all_clusters", index=False)
	for cluster_name, cluster_table in per_cluster_tables.items():
		cluster_table.to_excel(excel_writer, sheet_name=f"cluster_{cluster_name}", index=False)

# Save the finished AnnData object
adata.write_h5ad(output_directory / "pbmc3k_processed.h5ad", compression="gzip")

# Print the top 10 genes per cluster for a quick look
print("\nTop 10 DE genes per cluster:")
for cluster_name, cluster_table in per_cluster_tables.items():
	print(f"  Cluster {cluster_name} (n={cluster_sizes[cluster_name]}): {', '.join(cluster_table['gene'].head(10))}")
print(f"\nOutputs written to {output_directory}")
