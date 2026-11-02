# Scripts

Every script uses only the Python 3 standard library. Paths are passed as arguments.

## extract_articles.py

```bash
python3 extract_articles.py addgene.json articles.csv
```

Groups plasmids by `article.id` (falling back to `pubmed_id`, then `doi`) and writes one row per article.

| Column | Meaning |
|---|---|
| `article_id` | Addgene article ID. The page is `https://www.addgene.org/browse/article/<id>/` |
| `pubmed_id`, `doi` | Copied from the dump. Either can be empty |
| `url` | Addgene article page |
| `n_plasmids` | Number of plasmids citing this article |

The script prints counts: how many articles have a PubMed ID, a DOI, or neither.

## fetch_titles.py

```bash
CONTACT_EMAIL=you@example.org python3 fetch_titles.py articles.csv titles.csv [--addgene]
```

It fills in titles in three passes. Each pass handles only the rows still missing a title.

1. **PubMed** `esummary`, 200 IDs per request, about 3 requests per second (no API key needed).
   Fills `title`, `journal` (full journal name) and `year`.
2. **Crossref** `/works/<doi>` for rows that have a DOI. HTML tags in the title are removed.
   `CONTACT_EMAIL` is optional. When set, it goes into the User-Agent header, as Crossref asks.
3. **Addgene page** (only with `--addgene`): reads the `<title>` of the Addgene article page at 1 request per second.
   These rows are mostly unpublished deposits, and the "title" is a page name such as
   `Pieribone Lab AAV Arclight plasmids`, **not a paper title**.

Failed requests are retried 4 times with back-off. A 404 counts as "not found".

Output is `titles.csv`, written as UTF-8 with a BOM so that Excel shows non-ASCII characters correctly:

| Column | Meaning |
|---|---|
| `article_id`, `pubmed_id`, `doi`, `url`, `n_plasmids` | Copied from `articles.csv` |
| `title`, `journal`, `year` | Looked-up values |
| `title_source` | `pubmed`, `crossref`, `addgene_page`, or empty if not found |

To keep only real papers, filter `title_source` to `pubmed` or `crossref`.

## intersect_articles.py

```bash
python3 intersect_articles.py titles.csv other_list.csv matches.csv
```

See [sbolvisual-intersection.md](sbolvisual-intersection.md).

## extract_fasta.py

```bash
python3 extract_fasta.py addgene.json plasmids.fasta plasmids_meta.tsv
```

Writes one full sequence per plasmid, using the selection rule in [addgene-json.md](addgene-json.md#sequences).
Before writing, the sequence is upper-cased and every non-letter character is removed.

**FASTA**: header `>addgene_<plasmid_id> <addgene_full|user_full>`, 80 bases per line.

**plasmids_meta.tsv**: one row for every plasmid, including plasmids with no full sequence:

| Column | Meaning |
|---|---|
| `plasmid_id`, `name`, `description` | From the dump (whitespace collapsed) |
| `seq_source` | `addgene_full`, `user_full`, or `none` |
| `length` | Length of the exported sequence (0 if none) |
| `n_full_seqs` | How many full sequences the chosen list had (only the first is exported) |
| `seq_md5` | MD5 of the exported sequence. Use it to find identical plasmids |
| `vector_types`, `inserts` | `;`-separated |
| `backbone`, `bacterial_resistance`, `growth_strain` | From the dump |
| `article_id`, `pubmed_id`, `doi` | Join keys to `titles.csv` |
