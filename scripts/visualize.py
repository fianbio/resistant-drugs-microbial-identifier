
"""
Generate three core figures:
  1. Heatmap of AMR gene presence/absence, annotated by host
  2. Barplot of AMR gene burden per isolate, colored by host
  3. Co-occurrence network of AMR genes
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import networkx as nx

matrix = pd.read_csv(snakemake.input.matrix, index_col="sample")
metadata = pd.read_csv(snakemake.input.metadata, index_col="accession")

common = matrix.index.intersection(metadata.index)
matrix = matrix.loc[common]
metadata = metadata.loc[common]

sns.set_theme(style="white", font_scale=0.8)

# ------------------------------------------------------------------
# 1. Heatmap
# ------------------------------------------------------------------
gene_freq = matrix.sum(axis=0)
common_genes = gene_freq[gene_freq >= 2].index
plot_matrix = matrix[common_genes]

host_categories = metadata["host"].astype("category")
palette = sns.color_palette("tab10", n_colors=host_categories.cat.categories.size)
row_colors = metadata["host"].map(dict(zip(host_categories.cat.categories, palette)))

g = sns.clustermap(
    plot_matrix,
    cmap="Reds",
    row_colors=row_colors,
    linewidths=0.2,
    figsize=(max(10, len(common_genes) * 0.3), max(6, len(plot_matrix) * 0.3)),
    cbar_pos=(0.02, 0.8, 0.03, 0.15),
)
g.ax_heatmap.set_xlabel("AMR gene")
g.ax_heatmap.set_ylabel("Isolate")
g.savefig(snakemake.output.heatmap, dpi=200, bbox_inches="tight")
plt.close("all")

# ------------------------------------------------------------------
# 2. MDR gene-burden barplot
# ------------------------------------------------------------------
gene_count = matrix.sum(axis=1).sort_values(ascending=False)
plot_df = pd.DataFrame({"sample": gene_count.index, "n_genes": gene_count.values})
plot_df["host"] = plot_df["sample"].map(metadata["host"])

plt.figure(figsize=(max(8, len(plot_df) * 0.4), 5))
sns.barplot(data=plot_df, x="sample", y="n_genes", hue="host", dodge=False)
plt.xticks(rotation=90)
plt.ylabel("Number of AMR genes detected")
plt.xlabel("Isolate")
plt.title("AMR gene burden per isolate")
plt.tight_layout()
plt.savefig(snakemake.output.barplot, dpi=200)
plt.close("all")

# ------------------------------------------------------------------
# 3. Gene co-occurrence network
# ------------------------------------------------------------------
MIN_COOCCURRENCE = 3

cooccur = matrix[common_genes].T.dot(matrix[common_genes])
np.fill_diagonal(cooccur.values, 0)

G = nx.Graph()
for gene in common_genes:
    G.add_node(gene, weight=int(gene_freq[gene]))

for i, gene_i in enumerate(common_genes):
    for gene_j in common_genes[i + 1:]:
        weight = cooccur.loc[gene_i, gene_j]
        if weight >= MIN_COOCCURRENCE:
            G.add_edge(gene_i, gene_j, weight=int(weight))

# drop isolated nodes for a cleaner figure
G.remove_nodes_from(list(nx.isolates(G)))

plt.figure(figsize=(10, 10))
pos = nx.spring_layout(G, k=0.6, seed=42)
node_sizes = [G.nodes[n]["weight"] * 100 for n in G.nodes]
edge_widths = [G.edges[e]["weight"] * 0.6 for e in G.edges]

nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color="steelblue", alpha=0.8)
nx.draw_networkx_edges(G, pos, width=edge_widths, alpha=0.4)
nx.draw_networkx_labels(G, pos, font_size=8)
plt.axis("off")
plt.title("AMR gene co-occurrence network (min. 3 shared isolates)")
plt.tight_layout()
plt.savefig(snakemake.output.network, dpi=200)
plt.close("all")

print("Figures saved: heatmap, barplot, network.")