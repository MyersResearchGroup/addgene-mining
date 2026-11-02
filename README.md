# addgene-article-titles

Scripts for mining the Addgene plasmid JSON dump:

1. **Publication titles**: list every article that Addgene plasmids cite, with its title, journal and year
   (the dump only has DOI / PubMed ID, so the titles are looked up from PubMed and Crossref).
2. **Article-list intersection**: find which papers from an external list (for example, papers that use
   SBOL Visual) have plasmids in Addgene.
3. **Sequence export**: write one full sequence per plasmid to FASTA, plus a metadata table. These are the
   inputs for annotating plasmids with BLAST and counting genetic circuits.

The scripts need only Python 3 (standard library). No packages to install.

## Quick start

```bash
DUMP=addgene.json   # {"plasmids": [...], "updated": ..., "version": "2.0"}

# 1. Publication titles
python3 extract_articles.py $DUMP articles.csv
CONTACT_EMAIL=you@example.org python3 fetch_titles.py articles.csv titles.csv [--addgene]

# 2. Intersect with another article list (CSV/TSV with doi, pmid and/or title columns)
python3 intersect_articles.py titles.csv sbolvisual_papers.csv sbolvisual_in_addgene.csv

# 3. Sequences for annotation
python3 extract_fasta.py $DUMP plasmids.fasta plasmids_meta.tsv
```

`extract_articles.py` and `extract_fasta.py` load the whole dump into memory. A 1.6 GB dump needs about 8 GB of RAM.

## Scripts

| Script | Input | Output | Run time |
|---|---|---|---|
| `extract_articles.py` | Addgene JSON | `articles.csv`: one row per unique article | ~1 min |
| `fetch_titles.py` | `articles.csv` | `titles.csv`: adds title, journal, year | a few min; with `--addgene` add 40–60 min |
| `intersect_articles.py` | `titles.csv` + external list | matched rows with Addgene article info | seconds |
| `extract_fasta.py` | Addgene JSON | `plasmids.fasta` and `plasmids_meta.tsv` | ~1 min |

See [docs/scripts.md](docs/scripts.md) for every output column and the rules behind each step.

## Documentation

- [docs/addgene-json.md](docs/addgene-json.md): structure of the Addgene dump, the four sequence types, and dataset statistics
- [docs/scripts.md](docs/scripts.md): details of each script and its output columns
- [docs/sbolvisual-intersection.md](docs/sbolvisual-intersection.md): matching an external paper list (such as SBOL Visual papers) against Addgene
- [docs/circuit-annotation.md](docs/circuit-annotation.md): workflow for annotating plasmids with a parts library and counting circuits (in progress)

## Results from the 2026-01-21 dump

| | Count |
|---|---|
| Plasmids | 169,016 |
| Unique articles | 20,982 |
| Titles from PubMed / Crossref | 18,136 / 514 |
| Addgene page name only (mostly unpublished deposits) | 2,329 |
| No title found | 3 |
| Plasmids with a full sequence (in the FASTA) | 142,550 (142,265 distinct sequences, 1.04 Gbp) |

Data files (`*.json`, `*.csv`, `*.tsv`, `*.fasta`) are git-ignored, so outputs written inside the repo are never committed.
