import pandas as pd

EXPR_FILE = "prep/desmond_input/desmond_expr.tsv"
NETWORK_FILE = "prep/desmond_input/desmond_network.tsv"

print("Loading expression genes...")
expr = pd.read_csv(EXPR_FILE, sep="\t", index_col=0)
expr_genes = set(expr.index)

print("Loading network genes...")
net = pd.read_csv(NETWORK_FILE, sep="\t", header=None)
net_genes = set(net[0]).union(set(net[1]))

print("\n==============================")
print("GENE MATCHING REPORT")
print("==============================")

print("Expression genes:", len(expr_genes))
print("Network genes:", len(net_genes))

overlap = expr_genes.intersection(net_genes)
missing_expr = expr_genes - net_genes
missing_net = net_genes - expr_genes

print("Overlap genes:", len(overlap))
print("Overlap percentage:",
      round(100 * len(overlap) / len(expr_genes), 2), "%")

print("\nExample overlapping genes:")
print(list(overlap)[:10])

print("\nExample expression-only genes (not in network):")
print(list(missing_expr)[:10])

print("\nExample network-only genes (not in expression):")
print(list(missing_net)[:10])

print("\n==============================")

# Heuristic ID diagnosis
sample_gene = next(iter(expr_genes))

if sample_gene.startswith("ENSMUSG"):
    print("⚠ Expression uses Ensembl IDs.")
    print("Network uses gene symbols.")
    print("You need Ensembl → symbol mapping.")

elif "." in sample_gene:
    print("⚠ Gene IDs may contain version suffix (e.g., ENSMUSG...1).")
    print("You may need to strip version using split('.')")

elif sample_gene.upper() != sample_gene:
    print("✔ Gene symbols detected (mixed case is normal for mouse).")

else:
    print("✔ Gene ID format appears correct.")

print("==============================")

