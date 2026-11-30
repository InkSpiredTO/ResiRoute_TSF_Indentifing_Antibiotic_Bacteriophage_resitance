import argparse
from pathlib import Path

import pandas as pd


DATA_DIR = Path("data")
GENOMES_DIR = DATA_DIR / "genomes"
AMR_TABLE = DATA_DIR / "PATRIC_genomes_AMR.txt"


def current_genome_ids():
    df = pd.read_csv(AMR_TABLE, sep="\t", dtype=str)
    filtered = df.dropna(subset=["measurement_value", "genome_id", "taxon_id"])
    genomes = filtered[["taxon_id", "genome_name", "genome_id"]].drop_duplicates(
        subset=["genome_id"]
    )

    taxon_counts = genomes.groupby("taxon_id").size().sort_values(
        ascending=False, kind="stable"
    )
    top_taxa = taxon_counts.head(50).index.tolist()

    ecoli_genomes = genomes[
        genomes["genome_name"].str.contains(
            r"Escherichia\s+coli", case=False, na=False
        )
    ]
    if not ecoli_genomes.empty:
        ecoli_taxa = ecoli_genomes.groupby("taxon_id").size().sort_values(
            ascending=False
        )
        ecoli_taxon = ecoli_taxa.index[0]
        if ecoli_taxon not in top_taxa:
            top_taxa = top_taxa[:49] + [ecoli_taxon]

    representatives = genomes.drop_duplicates(subset=["taxon_id"]).set_index(
        "taxon_id"
    )
    return set(representatives.loc[top_taxa, "genome_id"])


def main():
    parser = argparse.ArgumentParser(
        description="Remove FASTA downloads outside the current 50-genome sample."
    )
    parser.add_argument(
        "--delete",
        action="store_true",
        help="Actually delete old FASTA files; without this flag, only list them.",
    )
    args = parser.parse_args()

    if not GENOMES_DIR.is_dir():
        raise FileNotFoundError(f"Genome directory not found: {GENOMES_DIR}")

    keep_ids = current_genome_ids()
    old_files = sorted(
        path
        for path in GENOMES_DIR.glob("*.fna")
        if path.stem not in keep_ids
    )

    if not old_files:
        print("No previous FASTA downloads to remove.")
        return

    action = "Deleting" if args.delete else "Would delete"
    print(f"{action} {len(old_files)} FASTA file(s):")
    for path in old_files:
        print(path)
        if args.delete:
            path.unlink()

    if not args.delete:
        print("\nDry run only. Re-run with --delete to remove these files.")


if __name__ == "__main__":
    main()
