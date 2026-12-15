#import libraries
import re
import subprocess
import tempfile
from collections import defaultdict
from difflib import get_close_matches
from pathlib import Path

import pandas as pd

from fetch_phage_data import download_phagedive_csv


ROOT = Path(__file__).resolve().parent
FASTA_DIR = ROOT / "data" / "genomes"
QUERY_FASTA = ROOT / "test_data" / "GCA_000008865.2_ASM886v2_genomic.fna"
AMR_TABLE = ROOT / "data" / "PATRIC_genomes_AMR.txt"
PHAGE_TABLE = ROOT / "phagedive_data.csv"
FASTA_EXTENSIONS = {".fasta", ".fa", ".fna", ".faa", ".fas"}

#Read organism name from fasta header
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


def _normalize_organism_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", str(name).lower()).strip()


def _organism_name_matches(bacteria_name: str, genome_name: str) -> bool:
    identified = _normalize_organism_name(bacteria_name)
    genome = _normalize_organism_name(genome_name)
    if not identified or not genome:
        return False
    if identified == genome:
        return True
    if identified in genome or genome in identified:
        return True

    # Match the binomial name even when one record contains a strain or subtype.
    identified_parts = identified.split()
    genome_parts = genome.split()
    return (
        len(identified_parts) >= 2
        and len(genome_parts) >= 2
        and identified_parts[:2] == genome_parts[:2]
    )


def get_amr_results(
    bacteria_name: str, amr_table: Path = AMR_TABLE
) -> list[dict[str, str]]:
    amr_table = Path(amr_table)
    if not amr_table.is_file():
        raise FileNotFoundError(f"PATRIC AMR table not found: {amr_table}")

    amr = pd.read_csv(amr_table, sep="\t", dtype=str, keep_default_na=False)
    required_columns = {
        "genome_name",
        "antibiotic",
        "resistant_phenotype",
        "measurement",
        "measurement_sign",
        "measurement_value",
        "measurement_unit",
    }
    missing_columns = required_columns.difference(amr.columns)
    if missing_columns:
        missing = ", ".join(sorted(missing_columns))
        raise ValueError(f"PATRIC AMR table is missing required columns: {missing}")

    matches = amr[
        amr["genome_name"].apply(
            lambda genome_name: _organism_name_matches(bacteria_name, genome_name)
        )
    ]
    if matches.empty:
        raise ValueError(
            f"No PATRIC AMR records found for identified bacterium: {bacteria_name}"
        )

    results: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for row in matches.itertuples(index=False):
        antibiotic = str(row.antibiotic).strip()
        phenotype = str(row.resistant_phenotype).strip() or "Not reported"

        sign = str(row.measurement_sign).strip()
        value = str(row.measurement_value).strip()
        if not value:
            value = str(row.measurement).strip()
        measurement = f"{sign}{value}" if value else ""

        unit = str(row.measurement_unit).strip()
        if measurement and unit:
            measurement = f"{measurement} {unit}"

        if not antibiotic:
            continue
        key = (
            antibiotic.strip().casefold(),
            phenotype.strip().casefold(),
            measurement.strip().casefold(),
        )
        if key in seen:
            continue
        seen.add(key)
        results.append(
            {
                "antibiotic": antibiotic,
                "phenotype": phenotype,
                "measurement": measurement or "Not reported",
            }
        )

    return sorted(results, key=lambda result: result["antibiotic"].lower())

#Give only the relevant information
def format_amr_results(bacteria_name: str, amr_table: Path = AMR_TABLE) -> str:
    results = get_amr_results(bacteria_name, amr_table)
    lines = [bacteria_name]
    seen: set[tuple[str, str, str]] = set()
    for result in results:
        key = (
            str(result["antibiotic"]).strip().casefold(),
            str(result["phenotype"]).strip().casefold(),
            str(result["measurement"]).strip().casefold(),
        )
        if key in seen:
            continue
        seen.add(key)
        lines.append(
            f"{result['antibiotic']} :{result['phenotype']} ({result['measurement']})"
        )
    return "\n".join(lines)


def get_phage_recommendations(
    bacteria_name: str, phage_table: Path = PHAGE_TABLE
) -> pd.DataFrame:
    phage_table = Path(phage_table)
    if not phage_table.is_file():
        raise FileNotFoundError(f"PhageDive CSV not found: {phage_table}")

    phages = pd.read_csv(
        phage_table, skiprows=1, dtype=str, keep_default_na=False
    )
    host_cols = [col for col in phages.columns if "host species" in col.lower()]
    if not host_cols:
        raise ValueError("PhageDive CSV does not contain host species data.")

    phage_cols = [
        col
        for col in ("ID", "Name", "Collection number")
        if col in phages.columns
    ]
    if phage_cols:
        phages[phage_cols] = phages[phage_cols].replace("", pd.NA).ffill().fillna("")

    matches = pd.Series(False, index=phages.index)
    for col in host_cols:
        matches |= phages[col].apply(
            lambda host: _organism_name_matches(bacteria_name, host)
        )

    recommendations = phages[matches].copy()
    identity_cols = [col for col in ("ID", "Name") if col in recommendations.columns]
    if identity_cols:
        recommendations = recommendations.drop_duplicates(subset=identity_cols)

    preferred_cols = [
        "ID",
        "Name",
        "Collection number",
        "Host species",
        "Recommended host",
        "Type cycle",
        "Morphotype",
        "Genus",
        "Family",
    ]
    display_cols = [col for col in preferred_cols if col in recommendations.columns]
    return recommendations[display_cols] if display_cols else recommendations


def _normalize_antibiotic_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", str(name).lower()).strip()


def find_antibiotic_result(
    query: str, results: list[dict[str, str]]
) -> tuple[list[dict[str, str]], str | None]:
    normalized_query = _normalize_antibiotic_name(query)
    if not normalized_query:
        return [], None

    available = {
        _normalize_antibiotic_name(result["antibiotic"]): result["antibiotic"]
        for result in results
    }
    normalized_available = list(available)

    if normalized_query in available:
        matches = [
            result
            for result in results
            if _normalize_antibiotic_name(result["antibiotic"])
            == normalized_query
        ]
        return matches, None

    partial_matches = [
        normalized_name
        for normalized_name in normalized_available
        if normalized_query in normalized_name
        or normalized_name in normalized_query
    ]
    if len(partial_matches) == 1:
        matches = [
            result
            for result in results
            if _normalize_antibiotic_name(result["antibiotic"]) == partial_matches[0]
        ]
        return matches, None

    suggestions = get_close_matches(
        normalized_query, normalized_available, n=1, cutoff=0.55
    )
    suggestion = available[suggestions[0]] if suggestions else None
    return [], suggestion


def format_selected_amr_results(
    query: str, results: list[dict[str, str]]
) -> str:
    matches, suggestion = find_antibiotic_result(query, results)
    if matches:
        lines = [
            f"{result['antibiotic']} :{result['phenotype']} "
            f"({result['measurement']})"
            for result in matches
        ]
        lines.append(format_majority_susceptibility(matches))
        return "\n".join(lines)
    if suggestion:
        normalized_suggestion = _normalize_antibiotic_name(suggestion)
        suggested_results = [
            result
            for result in results
            if _normalize_antibiotic_name(result["antibiotic"])
            == normalized_suggestion
        ]
        lines = [f"Did you mean : {suggestion}"]
        lines.extend(
            f"{result['antibiotic']} :{result['phenotype']} "
            f"({result['measurement']})"
            for result in suggested_results
        )
        lines.append(format_majority_susceptibility(suggested_results))
        return "\n".join(lines)
    return "No entry found try again"


def format_majority_susceptibility(results: list[dict[str, str]]) -> str:
    susceptible_count = sum(
        str(result["phenotype"]).strip().casefold()
        in {"susceptible", "suseptible"}
        for result in results
    )
    majority_susceptible = susceptible_count > len(results) / 2
    return f"Majority susceptible: {'Yes' if majority_susceptible else 'No'}"


def format_lytic_phage_recommendations(
    recommendations: pd.DataFrame, limit: int = 10
) -> str:
    if "Type cycle" not in recommendations.columns:
        return "No lytic bacteriophage recommendations found."

    lytic = recommendations[
        recommendations["Type cycle"].apply(
            lambda cycle: str(cycle).strip().casefold() == "lytic"
        )
    ]
    if lytic.empty:
        return "No lytic bacteriophage recommendations found."

    names = (
        lytic["Name"].astype(str).str.strip()
        if "Name" in lytic.columns
        else pd.Series([""] * len(lytic), index=lytic.index)
    )
    names = names[names != ""].head(limit)
    if names.empty:
        return "No lytic bacteriophage recommendations found."

    lines = ["\n\nTop 10 choices for bacteriophages:"]
    lines.extend(f"{index}. {name}" for index, name in enumerate(names, 1))
    return "\n".join(lines)


def format_susceptible_summary(
    results: list[dict[str, str]],
    limit: int = 10,
    phage_count: int | None = None,
    phage_recommendations: pd.DataFrame | None = None,
) -> str:
    susceptible = []
    for result in results:
        phenotype = str(result["phenotype"]).strip().casefold()
        if phenotype not in {"susceptible", "suseptible"}:
            continue

        measurement = str(result["measurement"]).strip()
        match = re.search(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)", measurement)
        if not match:
            continue

        susceptible.append(
            (
                float(match.group()),
                str(result["antibiotic"]).strip(),
                measurement,
            )
        )

    if not susceptible:
        lines = ["No susceptible antibiotic measurements found."]
        if phage_count is not None:
            lines.append(
                f"\n\nNumber of Bacteriophages that target the bacteria"
                f": {phage_count}"
            )
        if phage_recommendations is not None:
            lines.append(format_lytic_phage_recommendations(phage_recommendations))
        return "\n".join(lines)

    lowest_by_antibiotic: dict[str, tuple[float, str, str]] = {}
    for value, antibiotic, measurement in susceptible:
        key = antibiotic.casefold()
        current = lowest_by_antibiotic.get(key)
        if current is None or (value, antibiotic.casefold()) < (
            current[0],
            current[1].casefold(),
        ):
            lowest_by_antibiotic[key] = (value, antibiotic, measurement)

    ranked = sorted(
        lowest_by_antibiotic.values(),
        key=lambda item: (item[0], item[1].casefold()),
    )
    lines = [
        "\n\n Summary recommendation:\n"
        "\nTop 10 choices for antibiotics:"
    ]
    lines.extend(
        f"{index}. {antibiotic} :Susceptible ({measurement})"
        for index, (_, antibiotic, measurement) in enumerate(ranked[:limit], 1)
    )
    if phage_count is not None:
        lines.append(
            f"\n\nNumber of Bacteriophages that target the bacteria"
            f": {phage_count}"
        )
    if phage_recommendations is not None:
        lines.append(format_lytic_phage_recommendations(phage_recommendations))
    return "\n".join(lines)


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

#Run phage feature to recommend phages
def run_phage_mode(identified_bacteria: str) -> None:
    download_phagedive_csv(PHAGE_TABLE)
    phage_recommendations = get_phage_recommendations(
        identified_bacteria, PHAGE_TABLE
    )
    if phage_recommendations.empty:
        print(f"No PhageDive records found for host '{identified_bacteria}'.")
    else:
        print(
            "PhageDive host matches (not lab-confirmed susceptibility results):\n"
            f"{phage_recommendations.to_string(index=False)}"
        )

    while input("\nEnter (m) to return to the main menu: ").strip().lower() != "m":
        print("\nEnter (m) to return to the main menu.")


def run_antibiotic_mode(identified_bacteria: str) -> None:
    amr_results = get_amr_results(identified_bacteria)
    while True:
        antibiotic_input = input(
            "\nEnter antibiotic name(s), separated by commas "
            "\n (m) to return to the main menu\n :"
        ).strip()
        if antibiotic_input.lower() == "m" or not antibiotic_input:
            return

        antibiotic_queries = [
            query.strip()
            for query in antibiotic_input.split(",")
            if query.strip()
        ]
        for query in antibiotic_queries:
            print(format_selected_amr_results(query, amr_results))


def run_summary_mode(identified_bacteria: str) -> None:
    amr_results = get_amr_results(identified_bacteria)
    download_phagedive_csv(PHAGE_TABLE)
    phage_recommendations = get_phage_recommendations(
        identified_bacteria, PHAGE_TABLE
    )
    print(
        format_susceptible_summary(
            amr_results,
            phage_count=len(phage_recommendations),
            phage_recommendations=phage_recommendations,
        )
    )


if __name__ == "__main__":
    identified_bacteria = identify_bacteria()
    print()
    print("-" * (21 + len(identified_bacteria)))
    print(f"Identified sequence: {identified_bacteria}")
    print("-" * (21 + len(identified_bacteria)))
    print()

    #Code that enables the menu feature
    while True:
        mode = input(
            "\nChoose a mode: "
            "\n (s) summary"
            "\n (a) antibiotic search"
            "\n (p) phage susceptibility"
            "\n (q) quit\n :"
        ).strip().lower()
        if mode == "q":
            break
        if mode == "p":
            run_phage_mode(identified_bacteria)
        elif mode == "a":
            run_antibiotic_mode(identified_bacteria)
        elif mode == "s":
            run_summary_mode(identified_bacteria)
        elif mode != "m":
            print("Choose p, a, s, or q.")
