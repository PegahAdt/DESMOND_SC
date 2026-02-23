# downsample_by_var.py

## Purpose

Reduce a large single-cell RNA count matrix for downstream analysis (e.g., DESMOND) by:

- Randomly downsampling cells  
- Selecting top variable genes  
- Writing a reduced matrix  
- Reporting sparsity and class distribution  

---

## Inputs

### `data/RNA/counts_filtered.txt`

Tab-separated matrix:

```
gene | cell1 | cell2 | ...
```

---

### `data/celltype.txt`

Format:

```
atac.bc | rna.bc | celltype
```

---

## Output

### `data/RNA/counts_small.txt`

Reduced matrix containing:

- ≤ `MAX_CELLS` cells  
- Top `MAX_GENES` genes by variance  
