"""Summarize SYNBICT 2 annotations of the flagged MoClo parts as a label check.

For each flagged part, lists the library parts SYNBICT annotated on it (excluding the part itself),
as the "correct" labels, next to the label the part currently has in the MoClo library.

Usage: python3 summarize_problem_parts.py problem_parts.tsv synbict_out_dir out.tsv
"""
import collections
import csv
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_synbict as A  # noqa: E402


def main():
    parts_tsv, out_dir, out_path = sys.argv[1:4]
    rows = list(csv.DictReader(open(parts_tsv, encoding="utf-8"), delimiter="\t"))
    result = []
    for r in rows:
        if r["group"] == "group":
            continue
        base = re.sub(r"_payload.*|_sequence.*", "", r["display_id"])   # same name make_problem_part_fasta.py used
        xml = os.path.join(out_dir, base + ".xml")
        found = collections.Counter()
        if os.path.exists(xml):
            for pid, s, e in A.read_annotations(xml):
                if pid.startswith(base):
                    continue   # the part matching itself
                found[re.sub(r"_addgene_plasmid_\d+.*$", "", pid)] += 1
        correct = "; ".join(f"{k} (x{v})" if v > 1 else k for k, v in sorted(found.items()))
        result.append([r["library_file"], r["display_id"], r["group"], r["so_roles"],
                       correct if correct else "(no other library part annotated)"])
    with open(out_path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["library_file", "display_id", "flag", "wrong_label (SO role)", "correct_labels (other parts SYNBICT annotated on it)"])
        w.writerows(result)
    print(f"{len(result)} parts summarized -> {out_path}")


if __name__ == "__main__":
    main()
