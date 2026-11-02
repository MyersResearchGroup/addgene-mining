"""Extract one full sequence per plasmid to FASTA, plus a metadata TSV.

Sequence choice per plasmid: first entry of public_addgene_full_sequences
(Addgene's own NGS), else first of public_user_full_sequences (depositor's).
Plasmids with only partial sequences are skipped (listed in the TSV with
seq_source "none").
Usage: python3 extract_fasta.py addgene.json plasmids.fasta plasmids_meta.tsv
"""
import json, csv, sys, re, hashlib

src, fasta_out, meta_out = sys.argv[1:4]
plasmids = json.load(open(src, encoding="utf-8"))["plasmids"]
clean = re.compile(r"[^A-Za-z]")
cols = ["plasmid_id", "name", "seq_source", "length", "n_full_seqs", "seq_md5",
        "vector_types", "backbone", "bacterial_resistance", "growth_strain",
        "inserts", "article_id", "pubmed_id", "doi", "description"]
n = 0
with open(fasta_out, "w") as fa, open(meta_out, "w", newline="", encoding="utf-8") as mt:
    w = csv.writer(mt, delimiter="\t")
    w.writerow(cols)
    for p in plasmids:
        s = p.get("sequences") or {}
        seq, source, nfull = "", "none", 0
        for key, label in [("public_addgene_full_sequences", "addgene_full"),
                           ("public_user_full_sequences", "user_full")]:
            if s.get(key):
                nfull = len(s[key])
                seq = clean.sub("", s[key][0].get("sequence") or "").upper()
                source = label
                break
        if seq:
            fa.write(f">addgene_{p['id']} {source}\n")
            for i in range(0, len(seq), 80):
                fa.write(seq[i:i + 80] + "\n")
            n += 1
        a = p.get("article") or {}
        c = p.get("cloning") or {}
        flat = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
        w.writerow([p["id"], flat(p.get("name")), source if seq else "none", len(seq), nfull,
                    hashlib.md5(seq.encode()).hexdigest() if seq else "",
                    ";".join(c.get("vector_types") or []), flat(c.get("backbone")),
                    flat(p.get("bacterial_resistance")), flat(p.get("growth_strain")),
                    ";".join(flat(i.get("name")) for i in p.get("inserts") or []),
                    a.get("id"), a.get("pubmed_id"), a.get("doi"), flat(p.get("description"))])
print(f"plasmids: {len(plasmids)} | written to FASTA: {n}")
