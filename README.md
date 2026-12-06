<style>
body {
  background-color: #f2b3f2;
}
</style>

<div bgcolor="#f2b3f2" style="background-color:#f2b3f2; padding:1rem;">

# 🧬💻 ResiScan 💻🧬
<p align="center"> 🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸</p>

<p align="center">
  <a href="#how-it-works"><img alt=" ⚙️ How it works" src="https://img.shields.io/badge/HOW%20IT%20WORKS-14213D?style=for-the-badge"></a>
  <a href="#current-status"><img alt=" 🌸 Current status" src="https://img.shields.io/badge/CURRENT%20STATUS-7B2CBF?style=for-the-badge"></a>
  <a href="#requirements"><img alt=" ✅ Requirements" src="https://img.shields.io/badge/REQUIREMENTS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
  <a href="#run"><img alt=" 🏁 Run" src="https://img.shields.io/badge/RUN-14213D?style=for-the-badge"></a>
  <a href="#project-layout"><img alt=" 📋 Project layout" src="https://img.shields.io/badge/PROJECT%20LAYOUT-7B2CBF?style=for-the-badge"></a>
  <a href="#notes-and-limitations"><img alt=" 📝 Notes and limitations" src="https://img.shields.io/badge/NOTES%20AND%20LIMITATIONS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
</p>

### 🧬 From bacterial sequence to antibiotic-resistance profile

ResiScan compares a bacterial nucleotide sequence against a local collection of reference genomes with **BLAST**, identifies the best-matching organism, and displays the antibiotic resistance records associated with that organism in the PATRIC AMR table.

> 💻 **Research software:** ResiScan reports database matches. It is not a clinical diagnostic tool and should not be used by itself to make treatment decisions.

> 🐍 **This project was made with the Python Programming langauge**

<a id="how-it-works"></a>
## ⚙️ How it works

```text
Query FASTA
    │
    ▼
BLAST search against local reference genomes
    │
    ▼
Best organism match (query coverage, then bit score)
    │
    ▼
Match organism name to PATRIC AMR records
    │
    ▼
Antibiotic, phenotype, and measurement report
```

For each reference genome, ResiScan reads its organism name from the FASTA header. It combines the reference files for a BLAST search, ranks matching organisms by covered query bases and then bit score, and uses the resulting organism name to look up antibiotic records. Repeated identical result combinations are shown once.

Example output:

```text
Escherichia coli
amikacin :Susceptible (measurement and unit)
ampicillin :Resistant (measurement and unit)
```

The report includes the phenotype and the recorded measurement/unit when available. Missing fields are labelled `Not reported`.

<a id="current-status"></a>
## 🌸 Current status

The bacterial-identification and antibiotic-resistance lookup workflow is implemented. Despite the repository name, bacteriophage-resistance analysis is not implemented yet. The query FASTA path is currently configured in [`main.py`](main.py) as `test_data/GCA_000008865.2_ASM886v2_genomic.fna`; interactive sequence entry or a command-line input option is not implemented yet.

<a id="requirements"></a>
## ✅ Requirements

- Python 3.9+
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) command-line tools: `makeblastdb` and `blastn`
- Python package: `pandas`
- Reference FASTA files under `data/genomes/`
- PATRIC AMR tab-separated table at `data/PATRIC_genomes_AMR.txt`

Install the Python dependency:

```bash
python -m pip install pandas
```

Make sure both BLAST+ commands are available on your `PATH`:

```bash
makeblastdb -version
blastn -version
```

The AMR table is a local data file and is ignored by Git; it is not included in this repository. Provide the table at the path above before running the program.

<a id="run"></a>
## 🏁 Run

From the repository root:

```bash
python main.py
```

The program uses the configured query sequence and local reference/data files, then prints the identified organism and its matching AMR records.

<a id="project-layout"></a>
## 📋 Project layout

| Path | Purpose |
| --- | --- |
| `main.py` | BLAST-based identification and AMR report generation |
| `test_data/` | Example query FASTA (E.coli)|
| `data/genomes/` | Reference genome FASTA files |
| `data/PATRIC_genomes_AMR.txt` | Local PATRIC AMR records (not tracked by Git) |
| `FASTA_FILES.txt` | Reference genome FASTA files and their bacterial genome names |
| `fetch_patric.py` | Helper script for downloading representative reference genomes |
| `clean_old_downloads.py` | Lists or removes genome FASTA files outside the selected reference sample |

<a id="notes-and-limitations"></a>
## 📝 Notes and limitations

- Results depend on which reference genomes and AMR records are available locally.
- AMR lookup is based on organism names in the table; records for a particular strain may not necessarily describe the query strain.
- The displayed phenotype and measurement are database records, not a newly calculated probability or resistance score.
- A missing BLAST match or missing organism AMR record is reported as an error rather than being presented as a successful result.
- Avoid committing private credentials or local environment files. No API credentials are required by the current workflow.

</div>
