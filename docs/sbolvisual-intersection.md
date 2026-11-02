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
| Title | `title`, `article_title`, `paper_title` |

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
