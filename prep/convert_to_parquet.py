import pandas as pd

INPUT = "data/RNA/counts_filtered.txt"
OUTPUT = "data/RNA/counts_filtered.parquet"

print("Loading full matrix (this is the only heavy step)...")

df = pd.read_csv(INPUT, sep="\t", index_col=0)

print("Saving as parquet...")
df.to_parquet(OUTPUT)

print("Done.")

