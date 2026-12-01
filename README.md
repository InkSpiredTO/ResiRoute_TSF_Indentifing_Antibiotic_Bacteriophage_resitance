# ResiScan: Antibiotic and Bacteriophage Resistance Detection

ResiScan identifies a bacterial sequence using BLAST reference genomes, then reports matching antibiotic resistance measurements from the PATRIC AMR dataset.

## Public repository safety

- This project has no required API keys or hosted API credentials.
- Do not commit `.env` files, private keys, tokens, passwords, or personal data.
- The PATRIC AMR table and downloaded genome data are local data sources and are excluded by [.gitignore](.gitignore).
- Keep generated Python caches and virtual environments out of commits.