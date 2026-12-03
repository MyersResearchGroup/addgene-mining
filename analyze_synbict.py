"""Call genetic circuits and preliminary functions from SYNBICT annotation output.

Inputs:
  xml_dir      SYNBICT output, one SBOL file per plasmid (<plasmid_id>.xml)
  library_dir  the parts-library SBOL files used for annotation
  meta.tsv     plasmids_meta.tsv from extract_fasta.py (names, vector types, inserts)
  titles.csv   titles.csv from fetch_titles.py (article titles)
  out_dir      receives index.html and plasmid_calls.tsv

Usage: python3 analyze_synbict.py xml_dir library_dir plasmids_meta.tsv titles.csv out_dir

Rules (provisional; see docs/synbict-analysis.md):
  - A part's class comes from its SO role in the library (promoter, CDS) and from the
    Addgene record of the library plasmid (vector type, insert).
  - A regulator is a CDS whose Addgene vector type is "Transcription factor". Its family is the
    name in parentheses, e.g. "C0012m (lacI)_CD" -> laci.
  - A promoter belongs to a family when its name or insert contains a family keyword (PROMOTER_KEYWORDS).
  - A regulatory edge is a regulator and a cognate promoter of the same family on different,
    non-overlapping positions of the same plasmid.
  - Level 0: no edge. Level 1: one regulator family has edges. Level 2: two or more families.
  - Induction-only: level 1, the family is laci or arac, and no other regulator is annotated.
"""
import csv
import glob
import html
import os
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

S = "{http://sbols.org/v2#}"
RD = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
DC = "{http://purl.org/dc/terms/}"

SO_PROMOTER = "SO:0000167"
SO_CDS = "SO:0000316"

# family -> keywords (lower case) matched against the promoter's Addgene name and insert
PROMOTER_KEYWORDS = {
    "laci": ["laci", "ptac", "plac", "placiq", "laco"],
    "tetr": ["tetr", "ptet", "tetO"],
    "arac": ["arac", "pbad"],
    "luxr": ["luxr", "pluxb", "plux"],
    "phlf": ["phlf", "pphlf"],
    "cymr": ["cymr", "pcymrc"],
    "vanr": ["vanr", "pvanc"],
    "rhas": ["rhas", "prhab"],
    "nahr": ["nahr", "psaltt"],
}
# "<regulator> repressor|activator" in an insert, e.g. "lacI repressor and Ptac-lacO", "lambda repressor (cI857)"
REG_TEXT = re.compile(r"([A-Za-z0-9]+(?:-[A-Za-z0-9]+)*) (?:repressor|activator)")
REG_ALIAS = {"lambda": "ci", "ci857": "ci", "ci": "ci"}
REPORTER_WORDS = ["fluorescent", "luciferase", "gfp", "rfp", "yfp", "bfp", "mscarlet", "nanoluc",
                  "mcherry", "lacz", "reporter"]
CIRCUIT_WORDS = ["circuit", "toggle", "logic", "oscillat", "repressilator", "gate", "sensor"]


def norm_id(name):
    """Normalize a SBOL display id: drop the SYNBICT suffixes so annotations and library parts match."""
    name = re.sub(r"_comp(_\d+)?$", "", name)
    name = re.sub(r"_v\d+$", "", name)
    name = re.sub(r"_sequence$", "", name)
    return name


def family_from_regulator(name, inserts):
    m = re.search(r"\(([^)]+)\)", name or "")
    if m:
        return m.group(1).strip().lower()
    m = REG_TEXT.search(inserts or "")
    if m:
        fam = m.group(1).split("-")[0].lower()     # "luxR-PLuxB repressor" -> luxr
        return REG_ALIAS.get(fam, fam)
    return ""


def load_library(library_dir, meta):
    """Return {norm display id: dict(cls, reg_family, prom_family, name, inserts)}."""
    name_index = {r["name"]: r for r in meta.values()}
    parts = {}
    for f in glob.glob(os.path.join(library_dir, "*.xml")):
        for cd in ET.parse(f).getroot().iter(S + "ComponentDefinition"):
            disp = cd.find(S + "displayId").text
            roles = [x.get(RD + "resource").split("/")[-1] for x in cd.findall(S + "role")]
            m = re.search(r"addgene_plasmid_(\d+)", disp)
            rec = meta.get(m.group(1), {}) if m else {}
            if not rec:
                # Patron MoClo names have no Addgene ID; fall back to the Addgene record name
                rec = name_index.get(re.sub(r"_payload.*|_sequence.*", "", disp), {})
            name = rec.get("name", "")
            inserts = rec.get("inserts", "")
            # Addgene's "inserts" field carries the function labels (e.g. "Transcription factor",
            # "Recombinase", "Fluorescent reporter - RFP", "Cas9"); vector_types is the backbone class.
            if SO_PROMOTER in roles:
                cls = "promoter"
            elif "transcription factor" in inserts.lower():
                cls = "regulator"
            elif "recombinase" in inserts.lower():
                cls = "recombinase"
            elif "cas9" in inserts.lower():
                cls = "cas9"
            elif "fluorescent reporter" in inserts.lower() or any(w in (name + inserts).lower() for w in REPORTER_WORDS):
                cls = "reporter"
            elif SO_CDS in roles:
                cls = "cds"
            else:
                cls = "other"
            # a CDS whose insert names a repressor or activator is a regulator (e.g. C64m, cI857)
            if cls == "cds" and REG_TEXT.search(inserts):
                cls = "regulator"
            if "spacer" in inserts.lower():
                cls = "spacer"          # placeholder between units, not a promoter or terminator
            elif "grna" in inserts.lower():
                cls = "sgRNA"
            # reg_family: the regulator this part encodes; prom_family: the family of the promoter it contains.
            # A composite part (regulator gene + its promoter in one part) has both.
            reg_fam, prom_fam = "", ""
            if cls == "regulator":
                reg_fam = family_from_regulator(name, inserts)
            if cls == "promoter":
                text = (name + " " + inserts).lower()
                for k, words in PROMOTER_KEYWORDS.items():
                    if any(w.lower() in text for w in words):
                        prom_fam = k
                        break
                m = REG_TEXT.search(inserts)
                if m:
                    reg_fam = family_from_regulator("", inserts)
            parts[norm_id(disp)] = dict(cls=cls, reg_family=reg_fam, prom_family=prom_fam, name=name, inserts=inserts)
    return parts


def read_annotations(path):
    """Return (plasmid_name, [ (part_id, start, end) ]) for the top-level construct of one SYNBICT file."""
    root = ET.parse(path).getroot()
    top = None
    for cd in root.iter(S + "ComponentDefinition"):
        if cd.findall(S + "sequenceAnnotation"):
            top = cd
            break
    if top is None:
        return []
    anns = set()
    for a in top.findall(S + "sequenceAnnotation"):
        starts = [int(x.text) for x in a.iter(S + "start")]
        ends = [int(x.text) for x in a.iter(S + "end")]
        for comp in a.iter(S + "component"):
            ref = comp.get(RD + "resource")
            if not ref:
                continue
            pid = norm_id(ref.rstrip("/").split("/")[-2])
            anns.add((pid, min(starts), max(ends)))
    return sorted(anns, key=lambda x: (x[1], x[2]))


def overlaps(a, b):
    return not (a["end"] < b["start"] or b["end"] < a["start"])


def call_plasmid(anns, library, name, inserts):
    """Return a dict with the calls for one plasmid."""
    items = []
    for pid, s, e in anns:
        info = library.get(pid, {"cls": "unknown", "reg_family": "", "prom_family": "", "name": pid, "inserts": ""})
        items.append(dict(id=pid, start=s, end=e, **info))

    regs = [i for i in items if i["reg_family"]]
    proms = [i for i in items if i["prom_family"]]
    edges = []
    for r in regs:
        for p in proms:
            # same part: a composite regulator+promoter part regulates its own promoter; otherwise the
            # regulator and promoter must sit on different, non-overlapping positions
            same_part = r["id"] == p["id"]
            if p["prom_family"] == r["reg_family"] and (same_part or not overlaps(r, p)):
                edges.append((r["reg_family"], r["id"], p["id"]))
    families = sorted({e[0] for e in edges})

    if not families:
        level = 0
    elif len(families) == 1:
        level = 1
    else:
        level = 2
    other_reg_fams = {r["reg_family"] for r in regs}
    induction_only = level == 1 and families[0] in ("laci", "arac") and other_reg_fams <= set(families)

    has = lambda c: any(i["cls"] == c for i in items)
    reporters = sorted({i["name"] or i["id"] for i in items if i["cls"] == "reporter"})
    text = (name + " " + inserts).lower()
    flags = [w for w in CIRCUIT_WORDS if w in text]

    if has("cas9"):
        func = "CRISPR/Cas9 system"
    elif has("recombinase") and level == 0:
        func = "Recombinase tool"
    elif level >= 2:
        func = "Multi-regulator circuit candidate"
    elif level == 1 and has("reporter"):
        func = "Inducible reporter" if not induction_only else "Induction system (single repressor/activator + reporter)"
    elif level == 1:
        func = "Regulator-promoter pair, no reporter"
    elif has("reporter"):
        func = "Constitutive reporter/expression"
    elif items:
        func = "Other annotated parts"
    else:
        func = "No library parts annotated"

    return dict(
        n_parts=len(items),
        regulator_families=";".join(sorted({r["reg_family"] for r in regs})),
        n_edges=len(edges),
        edge_families=";".join(families),
        circuit_level=level,
        induction_only=induction_only,
        reporters=";".join(reporters),
        has_cas9=has("cas9"),
        has_recombinase=has("recombinase"),
        text_flags=";".join(flags),
        function=func,
        items=items,
    )


def load_meta(path):
    return {r["plasmid_id"]: r for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t")}


def load_titles(path):
    titles = {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            titles[r["article_id"]] = r["title"]
    return titles


def write_html(rows, out_path, stats):
    def esc(x):
        return html.escape(str(x))

    head = """<!DOCTYPE html><html><head><meta charset="utf-8"><title>SYNBICT circuit calls</title>
<style>
body{font-family:system-ui,sans-serif;margin:24px;color:#222}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{border-bottom:1px solid #ddd;padding:4px 6px;text-align:left;vertical-align:top}
th{cursor:pointer;background:#f4f4f4;position:sticky;top:0}
.cards{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:16px}
.card{border:1px solid #ddd;border-radius:6px;padding:8px 12px;min-width:150px}
.card b{font-size:20px;display:block}
details{margin:2px 0}
small{color:#666}
</style></head><body>
<h1>SYNBICT annotation: circuit calls and preliminary function</h1>
"""
    cards = "".join(f'<div class="card"><b>{esc(v)}</b>{esc(k)}</div>' for k, v in stats)
    cols = ["plasmid", "name", "article", "level", "induction_only", "edge_families", "function",
            "reporters", "parts", "text flags"]
    body = ['<div class="cards">' + cards + "</div>",
            '<p><small>Click a column header to sort. Level 0 = no regulator-promoter edge; '
            "1 = one regulator family; 2 = two or more families. Provisional rules: see docs/synbict-analysis.md.</small></p>",
            "<table id='t'><thead><tr>" + "".join(f"<th>{esc(c)}</th>" for c in cols) + "</tr></thead><tbody>"]
    for r in rows:
        link = f'<a href="https://www.addgene.org/{esc(r["plasmid_id"])}/">{esc(r["plasmid_id"])}</a>'
        detail = "".join(
            f"<div>{esc(i['start'])}-{esc(i['end'])} {esc(i['cls'])} "
            f"<b>{esc(i['name'] or i['id'])}</b> <small>{esc(i['id'])}</small></div>"
            for i in r["items"])
        body.append(
            "<tr>"
            f"<td>{link}</td><td>{esc(r['name'])}</td><td>{esc(r['article'])}</td>"
            f"<td>{r['circuit_level']}</td><td>{'yes' if r['induction_only'] else ''}</td>"
            f"<td>{esc(r['edge_families'])}</td><td>{esc(r['function'])}</td>"
            f"<td>{esc(r['reporters'])}</td><td>{r['n_parts']}"
            f"<details><summary>parts</summary>{detail}</details></td>"
            f"<td>{esc(r['text_flags'])}</td></tr>")
    tail = """</tbody></table>
<script>
document.querySelectorAll('th').forEach(function(th,idx){
  th.addEventListener('click',function(){
    var tb=document.querySelector('#t tbody');
    var rows=Array.from(tb.querySelectorAll('tr'));
    var asc=th.dataset.asc!=='1'; th.dataset.asc=asc?'1':'0';
    rows.sort(function(a,b){
      var x=a.children[idx].innerText, y=b.children[idx].innerText;
      var nx=parseFloat(x), ny=parseFloat(y);
      if(!isNaN(nx)&&!isNaN(ny)) return asc?nx-ny:ny-nx;
      return asc?x.localeCompare(y):y.localeCompare(x);
    });
    rows.forEach(function(r){tb.appendChild(r);});
  });
});
</script></body></html>"""
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(head + "\n".join(body) + tail)


def main():
    xml_dir, library_dir, meta_path, titles_path, out_dir = sys.argv[1:6]
    os.makedirs(out_dir, exist_ok=True)
    meta = load_meta(meta_path)
    titles = load_titles(titles_path)
    library = load_library(library_dir, meta)
    print(f"library parts: {len(library)} | by class: {dict(Counter(p['cls'] for p in library.values()))}")

    rows = []
    for path in sorted(glob.glob(os.path.join(xml_dir, "*.xml"))):
        pid = os.path.splitext(os.path.basename(path))[0]
        m = meta.get(pid, {})
        anns = read_annotations(path)
        call = call_plasmid(anns, library, m.get("name", ""), m.get("inserts", ""))
        call.update(plasmid_id=pid, name=m.get("name", ""), article=titles.get(m.get("article_id", ""), ""))
        rows.append(call)

    rows.sort(key=lambda r: (-r["circuit_level"], r["plasmid_id"]))
    cols = ["plasmid_id", "name", "article", "n_parts", "regulator_families", "n_edges", "edge_families",
            "circuit_level", "induction_only", "function", "reporters", "has_cas9", "has_recombinase", "text_flags"]
    with open(os.path.join(out_dir, "plasmid_calls.tsv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    stats = [("plasmids", len(rows))]
    stats += [(f"level {k}", v) for k, v in sorted(Counter(r["circuit_level"] for r in rows).items())]
    stats += [("induction only", sum(r["induction_only"] for r in rows))]
    stats += [("with reporter", sum(1 for r in rows if r["reporters"]))]
    write_html(rows, os.path.join(out_dir, "index.html"), stats)
    print("levels:", dict(Counter(r["circuit_level"] for r in rows)))
    print("functions:", dict(Counter(r["function"] for r in rows)))
    print("written to", out_dir)


if __name__ == "__main__":
    main()
