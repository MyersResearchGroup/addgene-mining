# addgene-mining

Python 3 (stdlib only) scripts for mining the Addgene plasmid JSON dump. See README.md and docs/ for usage and output columns.

## Project goals

1. Publication titles for every Addgene article. Done: `extract_articles.py` → `fetch_titles.py`.
2. Intersect a list of recent papers that use SBOL Visual with the Addgene article list. `intersect_articles.py` is written;
   waiting on the user's list.
3. **Main goal: estimate how many Addgene plasmids are genetic circuits.** Plan in docs/circuit-annotation.md:
   - Annotate all full sequences (no metadata pre-filter) with the user's parts library via BLAST. The user runs BLAST.
   - Then call circuits from the hits. Still to do: script the BLAST-hit parsing and circuit calling.
   - Still needed from the user: the parts library, a regulator → cognate promoter map, and their circuit definition.

## Conventions

- Scripts take paths as arguments. Data files (*.json, *.csv, *.tsv, *.fasta) are git-ignored and must never be committed.
- Loading the full dump needs ~8 GB RAM (machine has 15 GB). Use `json.load`; ijson is not installed.
- `fetch_titles.py` reads the Crossref contact email from `CONTACT_EMAIL`. Never hard-code an email in the code.
- Docs are in English. Talk to the user in Chinese.
- This is separate from the AddGene2SBOL Java repo (MyersResearchGroup, ~/git_repo/AddGene2SBOL). The user does not want these
  scripts in that repo.
