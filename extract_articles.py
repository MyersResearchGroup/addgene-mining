"""Extract unique articles (pubmed_id / doi) from the Addgene JSON dump."""
import json, csv, sys
from collections import Counter

src, out = sys.argv[1], sys.argv[2]
data = json.load(open(src, encoding="utf-8"))
plasmids = data["plasmids"]
arts, counts = {}, Counter()
no_article = 0
for p in plasmids:
    a = p.get("article")
    if not a:
        no_article += 1
        continue
    key = a.get("id") or a.get("pubmed_id") or a.get("doi")
    arts[key] = a
    counts[key] += 1
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["article_id", "pubmed_id", "doi", "url", "n_plasmids"])
    for k, a in arts.items():
        w.writerow([a.get("id"), a.get("pubmed_id"), a.get("doi"), a.get("url"), counts[k]])
v = list(arts.values())
print("plasmids:", len(plasmids), "| without article:", no_article)
print("unique articles:", len(v))
print("  with pubmed_id:", sum(1 for a in v if a.get("pubmed_id")))
print("  with doi:", sum(1 for a in v if a.get("doi")))
print("  with neither:", sum(1 for a in v if not a.get("pubmed_id") and not a.get("doi")))
print("article keys seen:", sorted({k for a in v for k in a}))
