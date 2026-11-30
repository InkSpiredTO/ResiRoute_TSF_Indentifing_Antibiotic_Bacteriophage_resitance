import glob
import os
import subprocess
import tempfile
import pandas as pd

# 1. Configuration (Your original directory is only ever opened in read-only mode)
fasta_dir = "data/genomes"
query_fasta = "data/genomes"
output_tsv = "blast_results.tsv"

# Use "nucl" + "blastn" for DNA/RNA, or "prot" + "blastp" for proteins
seq_type = "nucl"
blast_cmd = "blastn"
out_cols = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"

# 2. Run everything inside a temporary directory that auto-cleans up on exit
with tempfile.TemporaryDirectory() as tmpdir:
    combined_ref = os.path.join(tmpdir, "combined_references.fasta")
    db_path = os.path.join(tmpdir, "temp_blast_db")

    # Read from fasta_dir (read-only) and write combined copy to tmpdir
    with open(combined_ref, "w") as outfile:
        for filepath in glob.glob(os.path.join(fasta_dir, "*.f*a*")):
            filename = os.path.basename(filepath)
            with open(filepath, "r") as infile:
                for line in infile:
                    if line.startswith(">"):
                        # Prepend filename so you can trace matches back to the original file
                        outfile.write(f">{filename}|{line[1:]}")
                    else:
                        outfile.write(line)

    # Build the BLAST database inside tmpdir
    subprocess.run([
        "makeblastdb",
        "-in", combined_ref,
        "-dbtype", seq_type,
        "-out", db_path
    ], check=True)

    # Run BLAST against the temporary database and save results to your working folder
    subprocess.run([
        blast_cmd,
        "-query", query_fasta,
        "-db", db_path,
        "-out", output_tsv,
        "-outfmt", f"6 {out_cols}",
        "-evalue", "1e-5",
        "-num_threads", "4"
    ], check=True)

# 3. Parse results (tmpdir and all intermediate files are now deleted)
df = pd.read_csv(output_tsv, sep="\t", names=out_cols.split())
df[["source_file", "subject_id"]] = df["sseqid"].str.split("|", n=1, expand=True)

print(df[["qseqid", "source_file", "subject_id", "pident", "evalue"]].head())
