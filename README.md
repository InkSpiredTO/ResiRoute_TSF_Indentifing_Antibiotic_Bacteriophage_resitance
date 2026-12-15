# 🧬💻 ResiRoute (mini version) 💻🧬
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

ResiRoute compares a bacterial nucleotide sequence against a local collection of reference genomes with **BLAST**, identifies the best-matching organism, and displays the antibiotic resistance records associated with that organism in the PATRIC AMR table.

It also can use the identified organism name to find host-matching phage records in **PhageDive**. The phage feature reports database entries and metadata; it does not measure or predict phage susceptibility.

The summary feature combines the PATRIC and PhageDive results. It lists up to 10 antibiotics with the lowest recorded numeric measurements for bacteria to display susceptibility, reports the number of unique PhageDive entries that share the identified bacterium as a host, and lists up to 10 matching phages whose `Type cycle` is `Lytic`.

> ⚠️ **Disclaimer:** ResiRoute reports database matches. It is NOT a clinical diagnostic tool and should NOT be used by itself to make treatment decisions.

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
    ├──> PATRIC AMR lookup
    │        │
    │        ▼
    │    Antibiotic, phenotype, and measurement report
    │        │
    │        ▼
    │    Summary: Bacteria susceptible to smallest doses of given antibiotic
    │
    └──> PhageDive host matching
             │
             ▼
         Phage identity and host metadata
              │
              ▼
         Unique matching entry count
```

For each reference genome, ResiRoute reads its organism name from the FASTA header. It combines the reference files for a BLAST search, ranks matching organisms by covered query bases and then bit score, and uses the resulting organism name to look up antibiotic and bacteriophage records. Repeated identical result combinations are shown once in the outputs.
#### 💊 Antibiotic database querying
In antibiotic search, ResiRoute:

1. Takes one or more antibiotic names separated by commas.
2. Reads the PATRIC AMR records for the bacterium identified by BLAST.
3. Matches each antibiotic name exactly or by a partial name and offers a close suggestion when no match is found.
4. Displays matching records with the fields `antibiotic`, `phenotype`, and `measurement`.
5. Adds a `Majority susceptible: Yes/No` line based on whether more than half of the matching entries are labeled `Susceptible` or `Suseptible`.

The antibiotic search uses PATRIC AMR data, not a clinical susceptibility test. A measurement may include a sign and unit when they are available in the database.

#### 🦠 Phage host matching

In phage susceptibility, ResiRoute:

1. Downloads the PhageDive CSV containing host-species and `Type cycle` data.
2. Saves the dataset to `phagedive_data.csv` in the repository directory.
3. Reads all `Host species` columns and compares each host name with the organism identified by BLAST.
4. Displays matching records with available fields such as phage ID, name, collection number, recommended host, `Type cycle`, morphotype, genus, and family.

Host matching is based on normalized organism names. It supports exact names, names contained within longer host names, and matching binomial names (the first two name parts) even when strain or subtype text differs. Duplicate phage records are removed when both `ID` and `Name` are available.

PhageDive entries are literature/database host matches, **not** laboratory susceptibility tests. `main.py` downloads a fresh copy whenever phage or summary mode is selected, replacing the local dataset.

#### 📊 Summary Feature

Choose `s` from the main menu to display the summary. ResiRoute:

1. Reads the identified organism's PATRIC AMR records.
2. Keeps records whose phenotype is `Susceptible` (including the `Suseptible` spelling used by some records).
3. Finds a numeric measurement in each record and ranks unique antibiotics by their lowest recorded amount.
4. Prints up to 10 antibiotics, from the lowest amount to the highest.
5. Downloads the PhageDive CSV, reports the number of unique entries that match the identified bacterium, and lists up to 10 matching entries whose `Type cycle` is `Lytic`.

The summary only ranks records with a numeric measurement. Records with no numeric amount are omitted. The antibiotic ranking is a database-data summary, not a clinical recommendation or a measure of treatment effectiveness. Lytic phage entries are database records and are not evidence that a listed phage infects or clears the identified strain.

<a id="current-status"></a>
## 🌸 Current status

The bacterial-identification, antibiotic-resistance lookup, susceptible-antibiotic summary, and PhageDive host-match workflows are implemented in [`main.py`](main.py). The bacteria identified by BLAST is used to select matching phage records from the downloaded PhageDive CSV. Antibiotic search reports whether a majority of matching entries are susceptible, and the summary lists matching lytic phages. These database matches are not clinical treatment recommendations. The query FASTA path is currently configured as `test_data/GCA_000008865.2_ASM886v2_genomic.fna`; interactive sequence entry or a command-line input option is not implemented yet.

<a id="requirements"></a>
## ✅ Requirements

- Python 3.9+
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) command-line tools: `makeblastdb` and `blastn`
- Python package: `pandas`
- Reference FASTA files under `data/genomes/`
- PATRIC AMR tab-separated table at `data/PATRIC_genomes_AMR.txt`
- Internet access to download the host-filtered PhageDive CSV when phage or summary mode is used

If BLAST+ is not installed, install it from the terminal:

```bash
sudo apt install ncbi-blast+
```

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

PhageDive data is downloaded on demand to `phagedive_data.csv`. It is not required for antibiotic mode.

<a id="run"></a>
## 🏁 Run

From the repository root:

```bash
python main.py
```

The program uses the configured query sequence and local reference/data files, identifies the organism, then opens a menu for a susceptible-antibiotic summary, PhageDive host matches, or antibiotic lookup. Choose `s` for the summary, `p` for phage records, or `a` for antibiotic search. The summary returns to the menu after printing. In phage or antibiotic mode, enter `m` to return to the menu, or `q` to quit.

To download the PhageDive dataset without running the BLAST workflow, run:

```bash
python fetch_phage_data.py
```

The dataset is saved as `phagedive_data.csv` in the current directory. `main.py` downloads it automatically to `phagedive_data.csv` in the repository directory when phage or summary mode is selected. PhageDive host matches are database records, not lab-confirmed susceptibility tests or clinical treatment recommendations.

<a id="project-layout"></a>
## 📋 Project layout

| Path | Purpose |
| --- | --- |
| `main.py` | BLAST-based identification, AMR report generation, susceptible-antibiotic summary, and PhageDive host matching |
| `test_data/` | Example query FASTA (E.coli)|
| `data/genomes/` | Reference genome FASTA files |
| `data/PATRIC_genomes_AMR.txt` | Local PATRIC AMR records (not tracked by Git) |
| `FASTA_FILES.txt` | Reference genome FASTA files and their bacterial genome names |
| `fetch_patric.py` | Helper script for downloading representative reference genomes |
| `fetch_phage_data.py` | Download PhageDive CSV data |
| `phagedive_data.csv` | Downloaded PhageDive host and `Type cycle` records (generated on demand) |
| `clean_old_downloads.py` | Lists or removes genome FASTA files outside the selected reference sample |

<a id="notes-and-limitations"></a>
## 📝 Notes and limitations

- Results depend on which reference genomes and AMR records are available locally.
- AMR lookup is based on organism names in the table; records for a particular strain may not necessarily describe the query strain.
- The displayed phenotype and measurement are database records, not a newly calculated probability or resistance score.
- The summary extracts the first numeric value from each measurement and compares those values without normalizing units.
- Phage mode requires internet access and a valid response from the PhageDive CSV endpoint.
- Phage host matching is a database text-based name match; it is not evidence that a listed phage infects or clears the identified strain.
- Duplicate phage entries are removed only by matching `ID` and `Name` fields; other variations may remain in the PhageDive output.
- A missing BLAST match or missing organism AMR record is reported as an error rather than being presented as a successful result.
- Avoid committing private credentials or local environment files. No API credentials are required by the current workflow.
