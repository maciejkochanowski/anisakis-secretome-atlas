"""The rebuilt table must reproduce every count reported in Kochanowski et al. (2022)."""
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from build import build, mascot_mass  # noqa: E402

ROWS = build()


def n(pred):
    return sum(1 for p in ROWS if pred(p))


def test_proteins():
    assert len(ROWS) == 158                                         # Results 2.1
    assert n(lambda p: p["replicates_detected"] == 3) == 158         # all in three replicates
    # The paper reports 85 proteins with >= 2 unique peptides in all three replicates.
    # Supplementary File S1.2 gives 88 (column Seq(uniq)) or 82 (Seq(uniq+sig)); neither reproduces 85.
    assert n(lambda p: p["unique_peptides_min"] >= 2) == 88
    assert n(lambda p: p["mw_kda"] < 50) == 116
    assert n(lambda p: p["pi"] < 6.6) == 107
    # Paper: pI from 4 to 8.99. S1.1 lists ten proteins above 8.99, up to 9.89.
    assert min(p["pi"] for p in ROWS) == 4.0
    assert max(p["pi"] for p in ROWS) == 9.89
    assert n(lambda p: p["pi"] > 8.99) == 10


def test_nematode_es_homologues():
    # Paper definition: proteins of the comparison secretome with >= 70% similarity to an A. simplex protein.
    from build import load_sheets, num, NEMATODE_ES
    S = load_sheets()
    c = {lab: sum(1 for r in S[sh][3:] if r and r[0] is not None and (num(r[6]) or 0) >= 70)
         for sh, lab in NEMATODE_ES.items()}
    # Paper: A. suum adult 32. S1.6 contains 35 such hits (27 distinct A. simplex proteins).
    assert c == {"Ascaris suum adult": 35, "Ancylostoma caninum adult": 27, "Spirocerca lupi L3": 26,
                 "Toxocara canis larvae": 17, "Ascaris suum L3": 3}
    # Table view: distinct A. simplex proteins with a homologue in each comparison secretome.
    per = Counter(h.split(" (")[0] for p in ROWS for h in p.get("nematode_es", []))
    assert per == {"Ascaris suum adult": 27, "Ancylostoma caninum adult": 22, "Spirocerca lupi L3": 23,
                   "Toxocara canis larvae": 15, "Ascaris suum L3": 3}


def test_families():
    fams = {f for p in ROWS for f in p.get("families", [])}
    assert len(fams) == 143


def test_secretion_and_ev():
    assert n(lambda p: p["outcyte_classical"] == "Signal peptide") == 21
    assert n(lambda p: p["outcyte_ups"]) == 77
    assert n(lambda p: p.get("ev_known_anisakis")) == 6
    # Paper: 24 probable EV-associated proteins. S1.10 (top hits) at the stated cut-off gives 23 proteins,
    # 20 of them not among the six previously reported Anisakis EV proteins.
    assert n(lambda p: p.get("ev_homolog")) == 23
    assert n(lambda p: p.get("ev_homolog") and not p.get("ev_known_anisakis")) == 20


def test_enzymes_merops_kegg_deg():
    # Paper: "72 proteins were assigned to six enzyme classes" = 72 class assignments over 65 proteins.
    assert n(lambda p: p.get("enzyme_class")) == 65
    assert sum(len(p["enzyme_class"].split("; ")) for p in ROWS if p.get("enzyme_class")) == 72
    assert n(lambda p: "Hydrolases" in p.get("enzyme_class", "")) == 25
    # Paper: 36 MEROPS matches (27 proteases, 9 inhibitors). S1.16 (top hits) at the stated cut-off gives 33 (25, 8).
    assert n(lambda p: p.get("merops")) == 33
    assert n(lambda p: p.get("merops_kind") == "Protease") == 25
    assert n(lambda p: p.get("merops_kind") == "Protease inhibitor") == 8
    assert len({k for p in ROWS for k in p.get("kegg", [])}) == 44
    # Paper: 33 essential proteins. S1.18 gives 32 at >= 70.0%; a 33rd (A0A0M3JBK1) has 69.6%.
    assert n(lambda p: p.get("essential_deg")) == 32


def test_pathogenicity_allergens_hpi():
    assert n(lambda p: p.get("pathogenicity")) == 9
    assert n(lambda p: "VICTORS" in " ".join(p.get("pathogenicity", []))) == 8
    assert n(lambda p: p.get("allergen_farrp")) == 18
    assert n(lambda p: p.get("allergen_who_iuis")) == 1
    assert n(lambda p: p["hpi_human"]) == 18
    assert n(lambda p: p["hpi_herring"]) == 5
    assert len({h for p in ROWS for h in p["hpi_herring"]}) == 19


def test_sequences_match_reported_mass():
    # Every sequence must reproduce the mass given in S1.1 (Mascot average mass with the fixed
    # cysteine modification) to within 0.1%, which ties each sequence to the protein identified in 2022.
    assert all(p["sequence"] and p["length"] == len(p["sequence"]) for p in ROWS)
    worst = max(abs(mascot_mass(p["sequence"]) - p["mw_da"]) / p["mw_da"] for p in ROWS)
    assert worst < 0.001


def test_external_records_snapshot():
    # State of the external databases on the retrieval date stored in raw/external_records.tsv.
    assert n(lambda p: p["uniprot_active"]) == 125
    assert n(lambda p: not p["uniprot_active"] and p["uniparc"]) == 33
    assert n(lambda p: p["wbparasite"]) == 158
    assert n(lambda p: p["alphafold"]) == 139
    assert all(40 <= p["plddt"] <= 100 for p in ROWS if p["alphafold"])
