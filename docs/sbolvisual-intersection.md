# Intersecting an external paper list with Addgene

Goal: given a list of papers (for example, recent papers whose figures use SBOL Visual glyphs), find which ones
deposited plasmids in Addgene, and which plasmids those are.

## Input

A CSV or TSV file with a header row. The delimiter is detected automatically. The script looks for these
columns (header names are case-insensitive):

| Column found by header | Accepted header names |
|---|---|
| DOI | `doi` |
| PubMed ID | `pmid`, `pubmed_id`, `pubmed`, `pubmed id` |
| Title | `title`, `article`, `article_title`, `paper_title` |

Any subset of the three works, but DOIs give the most reliable matches. All other columns are copied to the output unchanged.

## Matching

Each paper is matched by the first rule that succeeds:

1. **DOI**: lower-cased, with any `https://doi.org/`, `dx.doi.org/` or `doi:` prefix and any trailing period removed
2. **PubMed ID**: digits only
3. **Title**: lower-cased, keeping only letters and digits. Matched only against titles from PubMed or Crossref,
   and only when the normalized title is longer than 20 characters. Addgene page names are never used for matching

## Run

```bash
python3 intersect_articles.py titles.csv sbolvisual_papers.csv sbolvisual_in_addgene.csv
```

The script prints how many papers from the list were found in Addgene. The output keeps only the matched rows, with
these columns added: `matched_by` (`doi` / `pmid` / `title`), `addgene_article_id`, `addgene_title`,
`addgene_n_plasmids` and `addgene_url`.

## From matched papers to plasmids

To list the plasmids, join `addgene_article_id` to `article_id` in `plasmids_meta.tsv`
(from `extract_fasta.py`). For example, with pandas:

```python
import pandas as pd
m = pd.read_csv("sbolvisual_in_addgene.csv")
p = pd.read_csv("plasmids_meta.tsv", sep="\t")
plasmids = p[p.article_id.isin(m.addgene_article_id)]
```

## Caveats

- Papers missing from the result may still be in Addgene, if the paper list has no DOI or PMID and the title is
  written differently (for example a preprint title versus the published title). Spot-check the unmatched rows by hand.
- Addgene links plasmids to one article. Plasmids that a later paper reused are linked only to the original paper.

## Worked example: SBOL curation list (2026-01-21 dump)

This section records one full run: the SBOL Visual best-practice curation spreadsheet matched against Addgene, and
the plasmids of the matched articles. The code is the scripts above; the steps below are how the inputs were made.

### 1. Article titles (`addgene_article_titles.csv`)

1. `extract_articles.py` reads the dump and writes `articles.csv`: one row per Addgene article, with `article_id`,
   `pubmed_id`, `doi`, `url` and `n_plasmids`.
2. `fetch_titles.py articles.csv titles.csv` looks up titles in three passes:
   PubMed `esummary` by PubMed ID, then Crossref by DOI for rows still missing a title. The Addgene article page
   (`--addgene`) is not used for matching. Its titles are page names, not paper titles. Each row records its source in
   `title_source` (`pubmed`, `crossref`, `addgene_page` or empty).
3. Result for the 2026-01-21 dump: 18,136 titles from PubMed, 514 from Crossref, 2,329 Addgene page names only,
   3 with no title (from the README).

`addgene_article_titles.csv` is the same file as `titles.csv`, copied into the repo.

### 2. Curation list (`SBOLVBestPracticeDataCuration.xlsx`)

- The spreadsheet has one sheet with 479 article rows and columns `Article`, `Person Evaluating`, `# Figures`,
  `# Appropriate for SBOL Visual`, `# Compliant with SBOL Visual`, `Best Practices`, `All Best Practice`, `Year`, `Month`.
- It has no DOI or PubMed ID column, so matching uses the title only. The column is named `Article`; this name was
  added to the title aliases in `intersect_articles.py`.
- The sheet has an active filter (`All Best Practice` = `Yes`, 56 rows visible). All 479 rows were used, including
  the hidden ones. No rows are duplicated: all 479 normalized titles are distinct.
- The `.xlsx` was read with the Python standard library (`zipfile` and `xml.etree`), using the sheet's shared strings,
  and written to a CSV in the scratch folder. That conversion is not in the repo.

### 3. Matching (`intersect_articles.py`)

```bash
python3 intersect_articles.py addgene_article_titles.csv <curation.csv> sbolvisual_in_addgene.csv
```

- Only title matching is possible (section 2). Titles are normalized to lower case with only letters and digits kept.
  Only Addgene titles whose `title_source` is `pubmed` or `crossref`, and whose normalized length is over 20
  characters, are compared.
- Result: 479 curation rows, 53 matched (`matched_by` = `title` for all 53).
- The two near-misses where the first 40 normalized characters agree were checked by hand. Both are different papers
  (for example "Metabolic engineering of Escherichia coli for limonene and perillyl alcohol production" against
  "Metabolic Engineering of Escherichia coli for De Novo Production of 1,5-Pentanediol" and "…1,3-Butanediol"), so
  they were not counted.
- The output `sbolvisual_in_addgene.csv` keeps the 53 matched rows with the columns `matched_by`,
  `addgene_article_id`, `addgene_title`, `addgene_n_plasmids` and `addgene_url`. The file is git-ignored.

### 4. From articles to plasmid sequences

1. The 53 `addgene_article_id` values were used to select rows of `plasmids_meta.tsv` (written by
   `extract_fasta.py`, one row per plasmid). This gives 537 plasmids (`article_id` in the 53 articles).
2. Four of these have `seq_source` = `none` (no full sequence in the dump) and were dropped. 533 plasmids remain.
3. The sequences were read from `plasmids.fasta` (written by `extract_fasta.py`, record `addgene_<plasmid_id>`).
   Each sequence was written to its own FASTA file, `plasmids/<plasmid_id>.fa`, in the scratch folder. All 533 were
   found in the FASTA; none were missing.

### 5. From 533 plasmids to circuit calls

- The 533 FASTA files were annotated with the MoClo libraries using SYNBICT (`-blastn -cir -np -ni -m 1`).
  Details are in [synbict-notes.md](synbict-notes.md).
- The annotations were then analysed with `analyze_synbict.py`. The outputs are `plasmid_calls.tsv` and `index.html`
  in `/home/sophia/addgene_data/synbict_analysis/`.
- Result: 4 plasmids with a level-1 regulatory edge (all lacI), 529 at level 0. Full method and open problems are
  in [moclo-library-audit.md](moclo-library-audit.md).
