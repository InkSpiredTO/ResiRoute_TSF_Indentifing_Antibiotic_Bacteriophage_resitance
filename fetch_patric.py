import pandas as pd
import subprocess
import os

df = pd.read_csv("data/PATRIC_genomes_AMR.txt", sep="\t", dtype=str)

filtered = df.dropna(subset=["measurement_value", "genome_id", "taxon_id"])
genomes = filtered[["taxon_id", "genome_name", "genome_id"]].drop_duplicates(
    subset=["genome_id"]
)

taxon_counts = genomes.groupby("taxon_id").size().sort_values(ascending=False, kind="stable")
top_taxa = taxon_counts.head(50).index.tolist()

ecoli_genomes = genomes[
    genomes["genome_name"].str.contains(r"Escherichia\s+coli", case=False, na=False)
]
if not ecoli_genomes.empty:
    ecoli_taxa = ecoli_genomes.groupby("taxon_id").size().sort_values(ascending=False)
    ecoli_taxon = ecoli_taxa.index[0]
    if ecoli_taxon not in top_taxa:
        top_taxa = top_taxa[:49] + [ecoli_taxon]

representatives = genomes.drop_duplicates(subset=["taxon_id"]).set_index("taxon_id")
genome_ids = representatives.loc[top_taxa, "genome_id"].tolist()

os.makedirs("data/genomes", exist_ok=True)
print(f"Downloading {len(genome_ids)} representative genomes across {len(top_taxa)} taxa...")

for gid in genome_ids:
    url = f"ftp://ftp.bvbrc.org/genomes/{gid}/{gid}.fna"
    out_path = f"data/genomes/{gid}.fna"
    if not os.path.exists(out_path):
        subprocess.run(
            ["curl", "--ftp-ssl", "--fail", "--show-error", "--insecure", url, "-o", out_path],
            check=True,
        )

print("Done! Files saved in data/genomes/")

