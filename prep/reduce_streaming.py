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

# Downsample cells
if len(all_cells) > MAX_CELLS:
    selected_cells = set(np.random.choice(all_cells, MAX_CELLS, replace=False))
else:
    selected_cells = set(all_cells)

# Determine which column indices to keep
keep_indices = [0]
selected_cell_list = []

for i, bc in enumerate(all_cells, start=1):
    if bc in selected_cells:
        keep_indices.append(i)
        selected_cell_list.append(bc)

print("Selected cells:", len(selected_cell_list))

print("First pass: computing gene sums...")

gene_sums = {}

with open(INPUT) as f:
    header = f.readline()

    for line in f:
        parts = line.strip().split("\t")
        gene = parts[0]

        total = 0
        for idx in keep_indices[1:]:
            val = parts[idx]
            if val not in ('0', '0.0', ''):
                total += float(val)

        gene_sums[gene] = total

# Select top genes
top_genes = set(sorted(gene_sums, key=gene_sums.get, reverse=True)[:MAX_GENES])

print("Second pass: writing reduced matrix...")

with open(INPUT) as f_in, open(OUTPUT, "w") as f_out:
    header = f_in.readline().strip().split("\t")

    # Write new header
    new_header = [header[0]] + selected_cell_list
    f_out.write("\t".join(new_header) + "\n")

    for line in f_in:
        parts = line.strip().split("\t")
        gene = parts[0]

        if gene in top_genes:
            row = [parts[i] for i in keep_indices]
            f_out.write("\t".join(row) + "\n")

print("Saved reduced matrix:", OUTPUT)

