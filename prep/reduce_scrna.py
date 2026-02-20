import pandas as pd
import numpy as np

INPUT = "data/RNA/counts_filtered.txt"
OUTPUT = "data/RNA/counts_small.txt"

MAX_CELLS = 10000
MAX_GENES = 5000

np.random.seed(42)

print("Reading header...")
with open(INPUT) as f:
    header = f.readline().strip().split("\t")

all_cells = header[1:]
print("Total cells:", len(all_cells))

# Select cells
if len(all_cells) > MAX_CELLS:
    selected_cells = np.random.choice(all_cells, MAX_CELLS, replace=False)
else:
    selected_cells = all_cells

print("Selected cells:", len(selected_cells))

print("Computing gene expression totals (fast mode)...")

reader = pd.read_csv(INPUT, sep="\t", index_col=0, chunksize=2000)

gene_sums = {}

for chunk in reader:
    chunk = chunk[selected_cells]
    sums = chunk.sum(axis=1)      # VECTORISED
    gene_sums.update(sums.to_dict())

print("Selecting top genes...")
top_genes = sorted(gene_sums, key=gene_sums.get, reverse=True)[:MAX_GENES]

print("Building reduced matrix...")

reader = pd.read_csv(INPUT, sep="\t", index_col=0, chunksize=2000)
filtered_chunks = []

for chunk in reader:
    chunk = chunk.loc[chunk.index.intersection(top_genes)]
    chunk = chunk[selected_cells]
    filtered_chunks.append(chunk)

expr_small = pd.concat(filtered_chunks)

expr_small.to_csv(OUTPUT, sep="\t")

print("Saved reduced matrix:", OUTPUT)
print("Final shape:", expr_small.shape)

