import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FASTA_DIR = ROOT / "data" / "genomes"
QUERY_FASTA = ROOT / "test_data" / "GCA_000008865.2_ASM886v2_genomic.fna"
FASTA_EXTENSIONS = {".fasta", ".fa", ".fna", ".faa", ".fas"}


def _read_organism_name(fasta_path: Path) -> str:
    with fasta_path.open() as fasta:
        for line in fasta:
            if line.startswith(">"):
                match = re.search(r"\[([^|\]]+)\s*\|\s*[^]]+\]", line)
                if match:
                    return match.group(1).strip().strip('"').strip()
                break

    raise ValueError(f"No organism annotation found in the first FASTA header: {fasta_path}")


def _covered_bases(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0

    intervals.sort()
    covered = 0
    start, end = intervals[0]
    for next_start, next_end in intervals[1:]:
        if next_start <= end + 1:
            end = max(end, next_end)
        else:
            covered += end - start + 1
            start, end = next_start, next_end
    return covered + end - start + 1


def identify_bacteria(fasta_dir: Path = FASTA_DIR, query_fasta: Path = QUERY_FASTA) -> str:
    if not fasta_dir.is_dir():
        raise FileNotFoundError(f"Reference directory not found: {fasta_dir}")
    if not query_fasta.is_file():
        raise FileNotFoundError(f"Query FASTA not found: {query_fasta}")

    fasta_files = sorted(
        path
        for path in fasta_dir.rglob("*")
        if path.is_file() and path.suffix.lower() in FASTA_EXTENSIONS
    )
    if not fasta_files:
        raise ValueError(f"No FASTA files found in {fasta_dir}")

    organism_names = {path.name: _read_organism_name(path) for path in fasta_files}
    out_columns = "qseqid sseqid pident length qstart qend bitscore"

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        combined_ref = tmp_path / "combined_references.fasta"
        db_path = tmp_path / "reference_db"
        results_path = tmp_path / "blast_results.tsv"

        with combined_ref.open("w") as combined:
            for fasta_path in fasta_files:
                with fasta_path.open() as fasta:
                    for line in fasta:
                        stripped = line.strip()
                        if not stripped:
                            continue
                        if stripped.startswith(">"):
                            combined.write(f">{fasta_path.name}|{stripped[1:]}\n")
                        else:
                            combined.write(f"{stripped.upper()}\n")

        subprocess.run(
            [
                "makeblastdb",
                "-in",
                str(combined_ref),
                "-dbtype",
                "nucl",
                "-out",
                str(db_path),
            ],
            check=True,
        )
        subprocess.run(
            [
                "blastn",
                "-query",
                str(query_fasta),
                "-db",
                str(db_path),
                "-out",
                str(results_path),
                "-outfmt",
                f"6 {out_columns}",
                "-evalue",
                "1e-5",
                "-num_threads",
                "4",
            ],
            check=True,
        )

        intervals_by_organism = defaultdict(lambda: defaultdict(list))
        bitscores_by_organism = defaultdict(float)
        with results_path.open() as results:
            for line in results:
                fields = line.split()
                if not fields:
                    continue
                query_id, subject_id = fields[0], fields[1]
                source_file = subject_id.split("|", 1)[0]
                organism = organism_names[source_file]
                query_start, query_end = sorted((int(fields[4]), int(fields[5])))
                intervals_by_organism[organism][query_id].append(
                    (query_start, query_end)
                )
                bitscores_by_organism[organism] += float(fields[6])

    if not intervals_by_organism:
        raise ValueError(f"No significant BLAST matches found for {query_fasta}")

    def rank(organism: str) -> tuple[int, float, str]:
        coverage = sum(
            _covered_bases(intervals)
            for intervals in intervals_by_organism[organism].values()
        )
        return coverage, bitscores_by_organism[organism], organism

    return max(intervals_by_organism, key=rank)


if __name__ == "__main__":
    print(identify_bacteria())
