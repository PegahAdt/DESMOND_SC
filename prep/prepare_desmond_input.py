import pandas as pd
import numpy as np
import gzip
import requests
import os
from tqdm import tqdm

# ==============================
# USER SETTINGS
# ==============================
EXPR_FILE = "data/RNA/counts_small.txt"
OUT_DIR = "prep/desmond_input"
STRING_SCORE_THRESHOLD = 700   # High-confidence edges
SPECIES_PREFIX = "10090."      # Mouse

os.makedirs(OUT_DIR, exist_ok=True)

# ==============================
# STEP 1 — Load expression matrix
# ==============================

print("Reading expression matrix...")
expr = pd.read_csv(EXPR_FILE, sep="\t", index_col=0)

print("Matrix shape:", expr.shape)
genes = expr.index.tolist()

print("\nFirst 10 genes:")
print(genes[:10])

# Detect ID type
if genes[0].startswith("ENSMUSG"):
    print("\nDetected Ensembl Mouse IDs.")
    gene_id_type = "ensembl"
else:
    print("\nDetected Gene Symbols.")
    gene_id_type = "symbol"

# ==============================
# STEP 2 — Download STRING network
# ==============================

print("\nDownloading STRING network...")

string_url = "https://stringdb-static.org/download/protein.links.detailed.v12.0/10090.protein.links.detailed.v12.0.txt.gz"
string_file = os.path.join(OUT_DIR, "10090.protein.links.detailed.v12.0.txt.gz")

if not os.path.exists(string_file):
    r = requests.get(string_url)
    with open(string_file, "wb") as f:
        f.write(r.content)

print("STRING network downloaded.")

# ==============================
# STEP 3 — Parse STRING edges
# ==============================

print("\nParsing STRING network...")

edges = []

with gzip.open(string_file, 'rt') as f:
    header = next(f)
    for line in tqdm(f):
        parts = line.strip().split()
        p1, p2 = parts[0], parts[1]
        score = int(parts[-1])

        if score >= STRING_SCORE_THRESHOLD:
            g1 = p1.replace(SPECIES_PREFIX, "")
            g2 = p2.replace(SPECIES_PREFIX, "")
            edges.append((g1, g2))

network_df = pd.DataFrame(edges, columns=["protein1", "protein2"])
print("Edges after score filter:", len(network_df))

# ==============================
# STEP 4 — Map STRING proteins → gene symbols
# ==============================

print("\nDownloading STRING mapping file...")

mapping_url = "https://stringdb-static.org/download/protein.info.v12.0/10090.protein.info.v12.0.txt.gz"
mapping_file = os.path.join(OUT_DIR, "10090.protein.info.v12.0.txt.gz")

if not os.path.exists(mapping_file):
    r = requests.get(mapping_url)
    with open(mapping_file, "wb") as f:
        f.write(r.content)

mapping = pd.read_csv(mapping_file, sep="\t")
mapping["protein_id"] = mapping["#string_protein_id"].str.replace(SPECIES_PREFIX, "", regex=False)
id_map = dict(zip(mapping["protein_id"], mapping["preferred_name"]))

network_df["gene1"] = network_df["protein1"].map(id_map)
network_df["gene2"] = network_df["protein2"].map(id_map)

network_df = network_df[["gene1", "gene2"]].dropna()

print("Edges after mapping to symbols:", len(network_df))

# ==============================
# STEP 5 — Intersect with your genes
# ==============================

expr_gene_set = set(genes)

network_df = network_df[
    (network_df["gene1"].isin(expr_gene_set)) &
    (network_df["gene2"].isin(expr_gene_set))
]

print("Edges after intersecting with expression genes:", len(network_df))

# ==============================
# STEP 6 — Save DESMOND input files
# ==============================

expr_out = os.path.join(OUT_DIR, "desmond_expr.tsv")
net_out = os.path.join(OUT_DIR, "desmond_network.tsv")

expr.to_csv(expr_out, sep="\t")
network_df.to_csv(net_out, sep="\t", header=False, index=False)

print("\nSaved files:")
print("Expression:", expr_out)
print("Network:", net_out)

# ==============================
# STEP 7 — Final Validation
# ==============================

network_genes = set(network_df["gene1"]).union(set(network_df["gene2"]))

print("\nValidation summary:")
print("Expression genes:", len(genes))
print("Network genes (after filtering):", len(network_genes))
print("Edges retained:", len(network_df))

print("\n✓ DESMOND input format ready.")

