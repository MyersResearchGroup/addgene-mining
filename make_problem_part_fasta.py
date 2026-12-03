"""Export the MoClo parts flagged in docs/moclo-library-audit.md as one FASTA file per part.

Flagged groups (same rules as the audit doc, sections 2 and 3.1):
  spacer     Addgene insert says "spacer" (typed as promoter, terminator or SO:0000755 in the library)
  sgRNA-type SO:0000804 part whose Addgene insert is not a gRNA
  element    SO:0000755 part (ITR, WPRE, FRT, LoxP, homology arm, marker/origin cassette)
  composite  pBP_P_* promoter whose Addgene insert names a regulator (regulator gene + promoter in one part)

Usage: python3 make_problem_part_fasta.py moclo_libs_dir plasmids_meta.tsv out_dir
Writes out_dir/problem_parts.tsv (one row per part with its group) and out_dir/fasta/<part>.fa
"""
import csv
import glob
import os
import re
import sys
import xml.etree.ElementTree as ET

S = "{http://sbols.org/v2#}"
RD = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
SO_PROMOTER = "SO:0000167"
SO_TERMINATOR = "SO:0000141"
SO_CDS = "SO:0000316"
SO_SGRNA_ROLE = "SO:0000804"
SO_ELEMENT = "SO:0000755"
REG_TEXT = re.compile(r"(?:repressor|activator)", re.I)


def base_name(display_id):
    return re.sub(r"_payload.*|_sequence.*", "", display_id)


def main():
    lib_dir, meta_path, out_dir = sys.argv[1:4]
    os.makedirs(os.path.join(out_dir, "fasta"), exist_ok=True)
    meta_rows = list(csv.DictReader(open(meta_path, encoding="utf-8"), delimiter="\t"))
    by_id = {r["plasmid_id"]: r for r in meta_rows}
    by_name = {r["name"]: r for r in meta_rows}

    rows = []
    for f in sorted(glob.glob(os.path.join(lib_dir, "*.xml"))):
        root = ET.parse(f).getroot()
        seqs = {s.get(RD + "about"): s.find(S + "elements").text.strip().upper()
                for s in root.iter(S + "Sequence") if s.find(S + "elements") is not None}
        for cd in root.iter(S + "ComponentDefinition"):
            disp = cd.find(S + "displayId").text
            roles = [x.get(RD + "resource").split("/")[-1] for x in cd.findall(S + "role")]
            m = re.search(r"addgene_plasmid_(\d+)", disp)
            rec = by_id.get(m.group(1), {}) if m else {}
            if not rec:
                rec = by_name.get(base_name(disp), {})
            insert = rec.get("inserts", "")
            reason = None
            if "spacer" in insert.lower():
                reason = "spacer"
            elif SO_SGRNA_ROLE in roles and "grna" not in insert.lower():
                reason = "sgRNA-type (not gRNA)"
            elif SO_ELEMENT in roles:
                reason = "element"
            elif disp.startswith("pBP_P_") and SO_PROMOTER in roles and REG_TEXT.search(insert):
                reason = "composite"
            if reason is None:
                continue
            seq_uri = cd.find(S + "sequence")
            if seq_uri is None or seq_uri.get(RD + "resource") not in seqs:
                rows.append((disp, reason, ",".join(roles), 0, os.path.basename(f), "NO SEQUENCE"))
                continue
            seq = seqs[seq_uri.get(RD + "resource")]
            with open(os.path.join(out_dir, "fasta", base_name(disp) + ".fa"), "w") as out:
                out.write(f">{base_name(disp)}\n{seq}\n")
            rows.append((disp, reason, ",".join(roles), len(seq), os.path.basename(f), insert[:60]))

    with open(os.path.join(out_dir, "problem_parts.tsv"), "w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["display_id", "group", "so_roles", "length", "library_file", "addgene_insert"])
        w.writerows(rows)
    counts = {}
    for r in rows:
        counts[r[1]] = counts.get(r[1], 0) + 1
    print("parts exported:", len(rows), counts)


if __name__ == "__main__":
    main()
