"""Look up article titles: PubMed esummary first, Crossref for DOI-only / misses.
Optional --addgene: scrape Addgene's article page for entries with neither ID
(these are usually unpublished deposits; the page title is like "X Lab ... plasmids").
Usage: python3 fetch_titles.py articles.csv titles.csv [--addgene]
"""
import csv, json, os, re, sys, time, html, urllib.request, urllib.parse

# Crossref asks clients to identify themselves; set CONTACT_EMAIL to join its "polite" pool
UA = {"User-Agent": "addgene-titles/1.0" + (f" (mailto:{os.environ['CONTACT_EMAIL']})" if os.environ.get("CONTACT_EMAIL") else "")}

def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if getattr(e, "code", None) == 404:
                return None
            time.sleep(2 * (i + 1))
    return None

src, out = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(src, encoding="utf-8")))
for r in rows:
    r.update(title="", journal="", year="", title_source="")

# 1) PubMed, 200 ids per request, ~3 req/s without an API key
pm = [r for r in rows if r["pubmed_id"]]
by_pmid = {r["pubmed_id"]: r for r in pm}
ids = list(by_pmid)
for i in range(0, len(ids), 200):
    chunk = ids[i:i + 200]
    txt = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(chunk))
    res = json.loads(txt).get("result", {}) if txt else {}
    for pid in chunk:
        d = res.get(pid)
        if d and d.get("title"):
            r = by_pmid[pid]
            r["title"] = html.unescape(d["title"]).strip()
            r["journal"] = d.get("fulljournalname") or d.get("source", "")
            r["year"] = (d.get("pubdate") or "")[:4]
            r["title_source"] = "pubmed"
    print(f"pubmed {min(i + 200, len(ids))}/{len(ids)}", flush=True)
    time.sleep(0.4)

# 2) Crossref for anything with a DOI still lacking a title
cr = [r for r in rows if not r["title"] and r["doi"]]
for n, r in enumerate(cr, 1):
    txt = get("https://api.crossref.org/works/" + urllib.parse.quote(r["doi"].strip()))
    if txt:
        m = json.loads(txt)["message"]
        if m.get("title"):
            r["title"] = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html.unescape(m["title"][0]))).strip()
            r["journal"] = (m.get("container-title") or [""])[0]
            dp = (m.get("issued") or {}).get("date-parts") or [[None]]
            r["year"] = str(dp[0][0] or "")
            r["title_source"] = "crossref"
    if n % 100 == 0 or n == len(cr):
        print(f"crossref {n}/{len(cr)}", flush=True)
    time.sleep(0.1)

# 3) Optional: Addgene page title for entries with no IDs
if "--addgene" in sys.argv:
    ag = [r for r in rows if not r["title"] and r["url"]]
    for n, r in enumerate(ag, 1):
        txt = get(r["url"])
        m = re.search(r"<title>\s*(?:Addgene:\s*)?([^<]+?)\s*</title>", txt or "")
        if m:
            r["title"] = html.unescape(m.group(1))
            r["title_source"] = "addgene_page"
        if n % 100 == 0 or n == len(ag):
            print(f"addgene {n}/{len(ag)}", flush=True)
        time.sleep(1)

fields = ["article_id", "pubmed_id", "doi", "title", "journal", "year", "n_plasmids", "title_source", "url"]
with open(out, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
from collections import Counter
print("done:", Counter(r["title_source"] or "missing" for r in rows))
