"""Fetch protein sequences (UniProt) and structure-model availability (AlphaFold DB) for the 158 proteins.

Run once; the results are stored in raw/ so that build.py works offline.
  raw/uniprot_sequences.fasta
  raw/external_records.tsv   accession, UniProtKB status, UniParc id, sequence length,
                             WormBase ParaSite transcript, AlphaFold model id, mean pLDDT, retrieval date
"""
import csv
import datetime
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[1]


def get(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 * (attempt + 1))
        except Exception:
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"failed: {url}")


def main():
    wb = openpyxl.load_workbook(ROOT / "raw" / "Kochanowski2022_FileS1.xlsx", read_only=True, data_only=True)
    accs = [str(r[0]).strip() for r in list(wb["1"].iter_rows(values_only=True))[3:] if r and r[0]]
    today = datetime.date.today().isoformat()
    rows, fasta = [], []
    for i, acc in enumerate(accs, 1):
        u = get(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
        status, reason, uniparc, seq, wbps = "not found", "", "", "", ""
        if u:
            inactive = u.get("entryType") == "Inactive"
            status = "inactive" if inactive else "active"
            reason = (u.get("inactiveReason") or {}).get("deletedReason", "") if inactive else ""
        # UniParc keeps every sequence version, also for entries removed from UniProtKB, together with the
        # cross-reference to WormBase ParaSite. Take the record of the latest sequence version of the accession.
        hits = get(f"https://rest.uniprot.org/uniparc/search?query={acc}&fields=upi,accession&format=json&size=25")
        best = (0, "")
        for h in (hits or {}).get("results", []):
            for x in h.get("uniProtKBAccessions", []):
                if x.split(".")[0] == acc:
                    # an accession without a version suffix is the current sequence of an active entry
                    ver = int(x.split(".")[1]) if "." in x else 10**6
                    best = max(best, (ver, h["uniParcId"]))
        seqver, uniparc = best
        seqver = "current" if seqver == 10**6 else seqver
        if uniparc:
            up = get(f"https://rest.uniprot.org/uniparc/{uniparc}.json")
            seq = (up.get("sequence") or {}).get("value", "")
            ids = sorted({x["id"] for x in up.get("uniParcCrossReferences", [])
                          if x.get("database") == "WBParaSite" and x.get("active")
                          and (x.get("organism") or {}).get("taxonId") == 6269})
            wbps = ";".join(ids)
        a = get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
        af_id, plddt, af_len = "", "", ""
        if a:
            af_id = a[0].get("modelEntityId", "")
            plddt = a[0].get("globalMetricValue", "")
            af_len = len(a[0].get("sequence", "") or "")
        rows.append([acc, status, reason, uniparc, seqver, len(seq), wbps, af_id, plddt, af_len, today])
        if seq:
            fasta.append(f">{acc}\n" + "\n".join(seq[j:j + 60] for j in range(0, len(seq), 60)))
        print(i, acc, status, len(seq), af_id, plddt, file=sys.stderr)
    with open(ROOT / "raw" / "external_records.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "uniprot_status", "uniprot_inactive_reason", "uniparc", "sequence_version", "sequence_length",
                    "wbparasite_transcript", "alphafold_model",
                    "alphafold_mean_plddt", "alphafold_sequence_length", "retrieved"])
        w.writerows(rows)
    (ROOT / "raw" / "uniprot_sequences.fasta").write_text("\n".join(fasta) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
