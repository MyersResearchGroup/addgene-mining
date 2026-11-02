# addgene-article-titles

Extract the publication titles for every article referenced in an Addgene plasmid JSON dump
(`{"plasmids": [...]}`, each plasmid has `article: {id, pubmed_id, doi, url}` but no title).

Pure Python 3 standard library, no dependencies.

## Usage

```bash
# 1. Unique articles from the dump (loads the whole file; ~1.6 GB JSON needs ~8 GB RAM)
python3 extract_articles.py addgene.json articles.csv

# 2. Look up titles: PubMed esummary -> Crossref (DOI) -> optional Addgene page title
python3 fetch_titles.py articles.csv titles.csv            # a few minutes
python3 fetch_titles.py articles.csv titles.csv --addgene  # + ~40-60 min, 1 req/s to addgene.org
```

## Output (`titles.csv`, UTF-8 with BOM for Excel)

`article_id, pubmed_id, doi, title, journal, year, n_plasmids, title_source, url`

`title_source` is `pubmed`, `crossref`, `addgene_page` or empty (not found).
`addgene_page` entries are Addgene's page name (e.g. "X Lab ... plasmids"), usually for
unpublished deposits — not a paper title. Filter to `pubmed`/`crossref` for real papers.

Join back to plasmids via `plasmid["article"]["id"] == article_id`.

## Example run (dump updated 2026-01-21)

169,016 plasmids -> 20,982 unique articles: 18,136 PubMed, 514 Crossref,
2,329 Addgene page, 3 missing.
