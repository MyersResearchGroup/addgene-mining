"""Fold BLAST hits from origin-extended plasmid queries back to plasmid coordinates.

Input: outfmt 6 hits, with the columns
  qseqid sseqid pident length qstart qend sstart send evalue bitscore nident
where qseqid is the plasmid id (from make_blast_chunks.py) and sseqid the library part.
Coordinates are 1-based on the extended query (the plasmid followed by its first ext bases).

For each hit with plasmid length L:
  - qend <= L            : plain hit, kept as is (wrap = 0)
  - qstart > L          : lies in the copied bases, a duplicate of a hit at qstart-L, dropped
  - qstart <= L < qend  : spans the origin, kept with qend = qend - L and wrap = 1
                          (the part runs qstart..L, then 1..qend)

Usage: python3 fold_blast_hits.py hits.tsv plasmids_meta.tsv folded.tsv [hits2.tsv ...]
Hits are read as one stream per file; fields are kept as text except the coordinates.
"""
import csv
import sys


def read_lengths(path):
    with open(path, encoding="utf-8") as f:
        return {r["plasmid_id"]: int(r["length"]) for r in csv.DictReader(f, delimiter="\t")
                if r.get("length") and int(r["length"]) > 0}


def inside(a, b):
    """True if interval a = (lo, hi) lies within b = (lo, hi)."""
    return a[0] >= b[0] and a[1] <= b[1]


def flush(rows, w, counts):
    """Write one plasmid's rows. A plain hit inside the tail of a wrap hit for the same part is the same match
    (BLAST reports the tail twice), so it is dropped."""
    wraps = [r for r in rows if r[-1] == 1]
    for r in rows:
        if r[-1] == 0 and wraps:
            s_lo, s_hi = sorted((int(r[6]), int(r[7])))
            q = (int(r[4]), int(r[5]))
            if any(x[1] == r[1] and inside(q, (1, int(x[5]))) and inside((s_lo, s_hi), (min(int(x[6]), int(x[7])), max(int(x[6]), int(x[7]))))
                   for x in wraps):
                counts["dup"] += 1
                continue
        w.writerow(r)
        counts["kept"] += 1
        counts["wrap"] += r[-1]


def main():
    hits_paths = sys.argv[1:-2]
    meta_path, out_path = sys.argv[-2], sys.argv[-1]
    lengths = read_lengths(meta_path)
    cols = ["plasmid_id", "part_id", "pident", "length", "qstart", "qend", "sstart", "send",
            "evalue", "bitscore", "nident", "plasmid_len", "wrap"]
    counts = {"in": 0, "kept": 0, "wrap": 0, "copied": 0, "dup": 0}
    with open(out_path, "w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(cols)
        for path in hits_paths:
            cur, rows = None, []
            with open(path, encoding="utf-8") as f:
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    counts["in"] += 1
                    pid = p[0]
                    L = lengths.get(pid)
                    if L is None:
                        continue
                    qs, qe = int(p[4]), int(p[5])
                    if qs > L:
                        counts["copied"] += 1
                        continue
                    wrap = 0
                    if qe > L:
                        qe = qe - L
                        wrap = 1
                    if pid != cur and rows:
                        flush(rows, w, counts)
                        rows = []
                    cur = pid
                    rows.append([pid, p[1], p[2], p[3], qs, qe, p[6], p[7], p[8], p[9], p[10], L, wrap])
            if rows:
                flush(rows, w, counts)
    print(f"hits in {counts['in']} | kept {counts['kept']} (origin-spanning {counts['wrap']}) | "
          f"dropped copied-base {counts['copied']} | dropped duplicate tails {counts['dup']}")


if __name__ == "__main__":
    main()
