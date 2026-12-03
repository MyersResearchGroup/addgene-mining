"""Intersect an external article list (e.g. papers using SBOL Visual) with titles.csv.

Matching, in order: DOI (case-insensitive, URL/"doi:" prefix stripped) ->
PubMed ID -> normalized title (lowercase, alphanumerics only).
The external list is a CSV/TSV; columns are found by header name
(doi; pmid / pubmed_id / pubmed; title / article). Any subset of the three is fine.
Usage: python3 intersect_articles.py titles.csv other_list.csv matches.csv
"""
import csv, re, sys

def norm_doi(x):
    x = (x or "").strip().lower()
    x = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:\s*)", "", x)
    return x.rstrip(".")

def norm_title(x):
    return re.sub(r"[^a-z0-9]", "", (x or "").lower())

def norm_pmid(x):
    return re.sub(r"\D", "", str(x or ""))

def read_table(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        sample = f.read(4096); f.seek(0)
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        return list(csv.DictReader(f, dialect=dialect))

def find_col(row, names):
    for k in row:
        if k and k.strip().lower() in names:
            return k

titles_csv, other_csv, out_csv = sys.argv[1:4]
ours = read_table(titles_csv)
by_doi = {norm_doi(r["doi"]): r for r in ours if r["doi"]}
by_pmid = {norm_pmid(r["pubmed_id"]): r for r in ours if r["pubmed_id"]}
# addgene_page titles are lab/page names, not paper titles: never title-match them
by_title = {norm_title(r["title"]): r for r in ours
            if r["title"] and r["title_source"] in ("pubmed", "crossref") and len(norm_title(r["title"])) > 20}

other = read_table(other_csv)
if not other:
    sys.exit("empty list")
c_doi = find_col(other[0], {"doi"})
c_pmid = find_col(other[0], {"pmid", "pubmed_id", "pubmed", "pubmed id"})
c_title = find_col(other[0], {"title", "article", "article_title", "paper_title"})
print(f"columns used: doi={c_doi} pmid={c_pmid} title={c_title}")

out_fields = list(other[0].keys()) + ["matched_by", "addgene_article_id", "addgene_title",
                                      "addgene_n_plasmids", "addgene_url"]
n = 0
with open(out_csv, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=out_fields)
    w.writeheader()
    for row in other:
        hit, how = None, ""
        if c_doi and norm_doi(row[c_doi]) in by_doi:
            hit, how = by_doi[norm_doi(row[c_doi])], "doi"
        elif c_pmid and norm_pmid(row[c_pmid]) in by_pmid:
            hit, how = by_pmid[norm_pmid(row[c_pmid])], "pmid"
        elif c_title and norm_title(row[c_title]) in by_title:
            hit, how = by_title[norm_title(row[c_title])], "title"
        if hit:
            n += 1
            w.writerow({**row, "matched_by": how, "addgene_article_id": hit["article_id"],
                        "addgene_title": hit["title"], "addgene_n_plasmids": hit["n_plasmids"],
                        "addgene_url": hit["url"]})
print(f"external articles: {len(other)} | found in Addgene: {n}")
