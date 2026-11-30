"""Build the per-protein annotation table of the Anisakis simplex (s.s.) L3 secretome.

Sources (both CC BY 4.0, Kochanowski et al. 2022, Pathogens 11(2):246):
  raw/Kochanowski2022_FileS1.xlsx      Supplementary File S1 (sheets S1.1 to S1.20)
  raw/Kochanowski2022_PMC8879239.xml   JATS full text (Tables 4 and 5)

  raw/uniprot_sequences.fasta          sequences (UniParc), written by fetch_external.py
  raw/external_records.tsv            UniProtKB status, UniParc, WormBase ParaSite and AlphaFold DB records

Outputs:
  data/secretome_annotations.tsv   one row per protein
  data/secretome_annotations.json  same content with structured detail fields, used by index.html
  data/secretome_proteins.fasta    the 158 protein sequences
  index.html                       the browser, with the data embedded
"""
import csv
import json
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
XLSX = ROOT / "raw" / "Kochanowski2022_FileS1.xlsx"
JATS = ROOT / "raw" / "Kochanowski2022_PMC8879239.xml"
FASTA = ROOT / "raw" / "uniprot_sequences.fasta"
EXTERNAL = ROOT / "raw" / "external_records.tsv"

# BLAST cut-offs stated in the paper (Methods): e-value <= 1e-5 and similarity >= 70%.
EVALUE_MAX = 1e-5
SIM_MIN = 70.0

ACC_RE = re.compile(r"\|([A-Z0-9]{6,10})\|[A-Z0-9]+_ANISI")

# Proteins found in Anisakis extracellular vesicles in earlier work (paper, ref. 27).
KNOWN_ANISAKIS_EV = {"A0A0M3J0M4", "A0A0M3K9V2", "A0A0M3K4H2", "A0A0M3KAB8", "A0A0M3J718", "A0A0M3JAH0"}

# Accession of the single WHO/IUIS-listed allergen detected (Ani s 4, cystatin).
WHO_IUIS = {"Q14QT4": "Ani s 4"}

NEMATODE_ES = {  # S1 sheet -> comparison secretome
    "3": "Spirocerca lupi L3",
    "4": "Ancylostoma caninum adult",
    "5": "Toxocara canis larvae",
    "6": "Ascaris suum adult",
    "7": "Ascaris suum L3",
}

EC_CLASS = {"1": "Oxidoreductases", "2": "Transferases", "3": "Hydrolases", "4": "Lyases",
            "5": "Isomerases", "6": "Ligases", "7": "Translocases"}


RESIDUE_MASS = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388, "E": 129.1155,
                "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741,
                "M": 131.1926, "F": 147.1766, "P": 97.1167, "S": 87.0782, "T": 101.1051, "W": 186.2132,
                "Y": 163.1760, "V": 99.1326, "X": 111.0}  # X: mass Mascot assigns to an unknown residue
CYS_METHYLTHIO = 45.99  # fixed modification used in the Mascot search (beta-methylthiolation)


def mascot_mass(seq):
    """Average mass as reported by Mascot: unmodified chain plus the fixed cysteine modification."""
    return sum(RESIDUE_MASS[c] for c in seq) + 18.01528 + CYS_METHYLTHIO * seq.count("C")


def read_fasta(path):
    out = {}
    for block in Path(path).read_text(encoding="utf-8").split(">")[1:]:
        lines = block.strip().split("\n")
        out[lines[0].split()[0]] = "".join(lines[1:])
    return out


def acc_of(s):
    m = ACC_RE.search(str(s))
    return m.group(1) if m else None


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_sheets():
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    return {ws.title: list(ws.iter_rows(values_only=True)) for ws in wb.worksheets}


def jats_table(root, label):
    def txt(e):
        return " ".join("".join(e.itertext()).split())
    for tw in root.iter("table-wrap"):
        lab = tw.find("label")
        if lab is not None and txt(lab) == label:
            return [[txt(c) for c in tr] for tr in tw.iter("tr")]
    raise KeyError(label)


def build():
    S = load_sheets()
    P = {}
    order = []
    for r in S["1"][3:]:
        if not r or not r[0]:
            continue
        acc = str(r[0]).strip()
        order.append(acc)
        P[acc] = {
            "accession": acc,
            "protein_name": str(r[1]).strip(),
            "gene": (str(r[2]).strip() if r[2] else ""),
            "mw_da": int(r[3]),
            "mw_kda": round(float(r[3]) / 1000, 2),
            "pi": float(r[4]),
        }

    # S1.2 Mascot results per biological replicate
    rep = None
    masc = defaultdict(dict)
    for r in S["2"][3:]:
        if not r or r[0] is None:
            continue
        m = re.match(r"Biological replicate no\. (\d)", str(r[0]))
        if m:
            rep = int(m.group(1))
            continue
        if rep and str(r[0]).strip() in P:
            masc[str(r[0]).strip()][rep] = {"uniq": int(r[5]), "score": num(r[8]), "empai": num(r[9]), "cov": num(r[7])}
    for acc, p in P.items():
        reps = masc.get(acc, {})
        p["replicates"] = [[k, reps[k]["uniq"], reps[k]["cov"], reps[k]["score"], reps[k]["empai"]] for k in sorted(reps)]
        p["replicates_detected"] = len(reps)
        p["unique_peptides_min"] = min((v["uniq"] for v in reps.values()), default=0)
        p["mascot_score_mean"] = round(sum(v["score"] for v in reps.values()) / len(reps), 1) if reps else None
        p["empai_mean"] = round(sum(v["empai"] for v in reps.values()) / len(reps), 2) if reps else None

    # S1.3-S1.7 homologues in ES products of other nematodes
    for sheet, label in NEMATODE_ES.items():
        best = {}
        for r in S[sheet][3:]:
            if not r or r[0] is None:
                continue
            acc = acc_of(r[3])
            e, sim = num(r[5]), num(r[6])
            if acc in P and e is not None and sim is not None and e <= EVALUE_MAX and sim >= SIM_MIN:
                best[acc] = max(best.get(acc, 0), sim)
        for acc, sim in best.items():
            P[acc].setdefault("nematode_es", []).append(f"{label} ({sim:.1f}%)")

    # S1.9 protein families (InterProScan)
    for r in S["9"][3:]:
        if not r or r[0] is None or r[2] is None:
            continue
        for tok in str(r[2]).split(","):
            acc = acc_of(tok.strip())
            if acc in P:
                m = re.match(r"\((IPR\d+)\)\s*(.+)", str(r[0]).strip())
                P[acc].setdefault("families", []).append(str(r[0]).strip())
                P[acc].setdefault("families_s", []).append([m.group(1), m.group(2)])

    # S1.10 homologues of EV-associated proteins of A. suum, B. malayi, N. brasiliensis
    for r in S["10"][3:]:
        if not r or r[0] is None:
            continue
        acc = acc_of(r[0])
        e, sim = num(r[5]), num(r[6])
        if acc in P and e is not None and sim is not None and e <= EVALUE_MAX and sim >= SIM_MIN:
            org = re.search(r"OS=(.+?) OX=", str(r[1]))
            name = str(r[1]).split(" OS=")[0].split(" ", 1)[-1]
            P[acc]["ev_homolog"] = f"{name}, {org.group(1) if org else ''} ({sim:.1f}%)"
    for acc in KNOWN_ANISAKIS_EV:
        if acc in P:
            P[acc]["ev_known_anisakis"] = True

    # S1.11 / S1.12 OutCyte secretion route
    unconv = {acc_of(r[0]): str(r[1]).strip() for r in S["11"][3:] if r and r[0]}
    conv = {acc_of(r[0]): str(r[1]).strip() for r in S["12"][3:] if r and r[0]}
    # The two OutCyte predictions were reported separately in the paper and can overlap.
    for acc, p in P.items():
        p["outcyte_classical"] = conv.get(acc, "")
        p["outcyte_ups"] = unconv.get(acc) == "UPS"

    # S1.13 GO and enzyme annotation
    for r in S["13"][3:]:
        if not r or r[0] is None:
            continue
        acc = acc_of(r[0])
        if acc not in P:
            continue
        P[acc]["go_n"] = int(r[1]) if r[1] else 0
        P[acc]["go_terms"] = str(r[3]) if r[3] else ""
        ids = [x.strip() for x in str(r[2] or "").split(";") if x.strip()]
        names = [x.strip() for x in str(r[3] or "").split(";") if x.strip()]
        if len(ids) == len(names):
            P[acc]["go_s"] = [[i[0], i[2:], n[2:]] for i, n in zip(ids, names)]
        ecs = str(r[4]) if r[4] else ""
        if ecs.startswith("EC:") or "EC:" in ecs:
            P[acc]["enzyme_codes"] = ecs
            P[acc]["enzyme_names"] = str(r[5]) if r[5] else ""
            classes = sorted({EC_CLASS[m] for m in re.findall(r"EC:(\d)", ecs) if m in EC_CLASS})
            P[acc]["enzyme_class"] = "; ".join(classes)

    # S1.16 MEROPS proteases and protease inhibitors
    for r in S["16"][3:]:
        if not r or r[0] is None:
            continue
        acc = acc_of(r[0])
        sim, e = num(r[3]), num(r[4])
        if acc in P and sim is not None and e is not None and e <= EVALUE_MAX and sim * 100 >= SIM_MIN:
            desc = str(r[1])
            code = re.search(r"\[([A-Z]\d\d\.[A-Z0-9]+)\]", desc)
            mer = re.search(r"(MER\d+)", desc)
            text = desc.split(" - ", 1)[-1].split(" [")[0] if " - " in desc else desc
            kind = "Protease inhibitor" if code and code.group(1).startswith("I") else "Protease"
            P[acc]["merops"] = f"{kind}: {text} [{code.group(1) if code else ''}] {mer.group(1) if mer else ''} ({sim*100:.1f}%)"
            P[acc]["merops_kind"] = kind
            P[acc]["merops_code"] = code.group(1) if code else ""

    # S1.17 KEGG pathways (C. elegans reference, KOBAS)
    for r in S["17"][3:]:
        if not r or r[0] is None or r[7] is None:
            continue
        for tok in re.findall(r"tr\|([A-Z0-9]+)\|", str(r[7])):
            if tok in P:
                P[tok].setdefault("kegg", []).append(str(r[0]).strip())
                P[tok].setdefault("kegg_s", []).append([str(r[2]).strip(), str(r[0]).strip()])

    # S1.18 DEG essential proteins
    for r in S["18"][3:]:
        if not r or r[0] is None:
            continue
        acc = acc_of(r[0])
        sim, e = num(r[3]), num(r[4])
        if acc in P and sim is not None and e is not None and e <= EVALUE_MAX and sim * 100 >= SIM_MIN:
            P[acc]["essential_deg"] = f"{r[2]} ({sim*100:.1f}%)"

    # S1.19 / S1.20 predicted host-parasite interactions (HPIDB 3.0)
    for sheet, key in (("19", "hpi_human"), ("20", "hpi_herring")):
        names = {str(r[9]).strip(): str(r[10]).strip() for r in S[sheet][4:] if r and r[9]}
        for r in S[sheet][4:]:
            if not r or r[4] is None:
                continue
            acc = acc_of(r[4])
            host = re.search(r"\|([A-Z0-9]+)\|", str(r[0]))
            if acc in P and host:
                h = host.group(1)
                P[acc].setdefault(key, {}).setdefault(h, [names.get(h, ""), set()])[1].add(str(r[8]).strip())

    # Table 4: pathogenicity-related proteins; Table 5: potential allergens (JATS full text)
    root = ET.parse(JATS).getroot()
    current = None
    for row in jats_table(root, "Table 4")[2:]:
        if len(row) == 7:
            current = row[0]
            db, hit, org, sim = row[2], row[4], row[5], row[6]
        else:
            db, hit, org, sim = row[0], row[2], row[3], row[4]
        if current in P:
            P[current].setdefault("pathogenicity", []).append(f"{db}: {hit}, {org} ({sim}%)")
    for row in jats_table(root, "Table 5")[2:]:
        acc = row[0]
        if acc in P:
            P[acc]["allergen_farrp"] = f"{row[3]}, {row[4]} ({row[5]}%)"
            P[acc]["allercatpro"] = row[6]
    for acc, name in WHO_IUIS.items():
        if acc in P:
            P[acc]["allergen_who_iuis"] = name

    # Sequences and external records (UniProtKB status, UniParc, WormBase ParaSite, AlphaFold DB)
    seqs = read_fasta(FASTA)
    with open(EXTERNAL, encoding="utf-8") as f:
        ext = {r["accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    for acc, p in P.items():
        e = ext[acc]
        p["sequence"] = seqs[acc]
        p["length"] = len(seqs[acc])
        p["uniprot_active"] = e["uniprot_status"] == "active"
        p["uniparc"] = e["uniparc"]
        p["wbparasite"] = [t.replace("-mRNA-1", "") for t in e["wbparasite_transcript"].split(";") if t]
        p["alphafold"] = e["alphafold_model"]
        p["plddt"] = float(e["alphafold_mean_plddt"]) if e["alphafold_mean_plddt"] else None
        p["retrieved"] = e["retrieved"]

    rows = [P[a] for a in order]
    for p in rows:
        for k in ("hpi_human", "hpi_herring"):
            d = p.get(k, {})
            p[k + "_s"] = [[h, d[h][0], "/".join(sorted(d[h][1]))] for h in sorted(d)]
            p[k] = sorted(d)
    return rows


TSV_COLS = [
    ("accession", "UniProt accession"), ("protein_name", "Protein name"), ("gene", "Gene"),
    ("length", "Length (aa)"), ("mw_kda", "MW (kDa)"), ("pi", "pI"), ("unique_peptides_min", "Unique peptides (min of 3 replicates)"),
    ("mascot_score_mean", "Mascot score (mean)"), ("empai_mean", "emPAI (mean)"),
    ("outcyte_classical", "OutCyte classical prediction"), ("outcyte_ups", "OutCyte UPS prediction"),
    ("ev", "EV evidence"),
    ("allergen", "Allergen evidence"), ("pathogenicity", "Pathogenicity-related homologues"),
    ("merops", "MEROPS"), ("essential_deg", "Essential (DEG)"), ("kegg", "KEGG pathways"),
    ("families", "InterPro families"), ("enzyme_class", "Enzyme class"), ("nematode_es", "Homologues in other nematode ES"),
    ("hpi_human_n", "Predicted human partners"), ("hpi_herring_n", "Predicted herring partners"),
    ("uniprot_status", "UniProtKB entry"), ("uniparc", "UniParc"), ("wbparasite_genes", "WormBase ParaSite gene"),
    ("alphafold", "AlphaFold DB model"), ("plddt", "AlphaFold mean pLDDT"),
]


def flat(p):
    ev = []
    if p.get("ev_known_anisakis"):
        ev.append("Reported in Anisakis EVs")
    if p.get("ev_homolog"):
        ev.append("Homologue of " + p["ev_homolog"])
    al = []
    if p.get("allergen_who_iuis"):
        al.append("WHO/IUIS: " + p["allergen_who_iuis"])
    if p.get("allergen_farrp"):
        al.append(f"FARRP: {p['allergen_farrp']}; AllerCatPro: {p['allercatpro']}")
    out = dict(p)
    out["ev"] = " | ".join(ev)
    out["allergen"] = " | ".join(al)
    for k in ("pathogenicity", "kegg", "families", "nematode_es"):
        out[k] = " | ".join(p.get(k, []))
    out["uniprot_status"] = "active" if p["uniprot_active"] else "removed from UniProtKB"
    out["wbparasite_genes"] = " | ".join(p["wbparasite"])
    out["hpi_human_n"] = len(p.get("hpi_human", []))
    out["hpi_herring_n"] = len(p.get("hpi_herring", []))
    return out


def main():
    rows = build()
    data = ROOT / "data"
    data.mkdir(exist_ok=True)
    with open(data / "secretome_annotations.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([h for _, h in TSV_COLS])
        for p in rows:
            fp = flat(p)
            w.writerow(["" if fp.get(k) is None else fp.get(k, "") for k, _ in TSV_COLS])
    with open(data / "secretome_proteins.fasta", "w", encoding="utf-8") as f:
        for p in rows:
            f.write(f">{p['accession']} {p['protein_name']} OS=Anisakis simplex OX=6269\n")
            f.write("\n".join(p["sequence"][i:i + 60] for i in range(0, p["length"], 60)) + "\n")
    payload = [flat(p) for p in rows]
    (data / "secretome_annotations.json").write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    tpl = (ROOT / "scripts" / "template.html").read_text(encoding="utf-8")
    html = tpl.replace("/*__DATA__*/[]", json.dumps(payload, ensure_ascii=False, separators=(",", ":")))
    (ROOT / "index.html").write_text(html, encoding="utf-8")
    print(f"{len(rows)} proteins written", file=sys.stderr)


if __name__ == "__main__":
    main()
