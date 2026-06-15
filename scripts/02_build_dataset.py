#!/usr/bin/env python3
"""
02_build_dataset.py
Build the longitudinal state matrix, the incident-VUS cohort (with all locked covariates,
HGVS c. notation, and GRCh38 coordinates), an allele-coordinate lookup, and a Markov-ready
long table. Reads the annual filtered snapshots from step 01.
"""
import os, csv, re, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

PANEL = ["BRCA1","BRCA2","PALB2","ATM","CHEK2","RAD51C","RAD51D","BARD1",
         "BRIP1","NBN","RAD51B","RAD54L","CDK12","FANCL","PPP2R2A"]
PANEL_SET = set(PANEL); BRCA = {"BRCA1","BRCA2"}
CORE = {"BRCA1","BRCA2","PALB2","RAD51C","RAD51D"}
YEARS = list(range(2015, 2026))
SNAP = {y: os.path.join(DATA, f"vs_{y}.tsv") for y in YEARS}
NEEDED = ["Name","GeneSymbol","ClinicalSignificance","ReviewStatus","NumberSubmitters",
          "Type","AlleleID","Assembly","Chromosome","PositionVCF",
          "ReferenceAlleleVCF","AlternateAlleleVCF","RS# (dbSNP)"]

def map_state(cs):
    s = (cs or "").lower()
    if "conflict" in s:               return "C"
    if "pathogenic" in s:             return "P"
    if "benign" in s:                 return "B"
    if "uncertain significance" in s: return "V"
    return None

def map_star(rs):
    s = (rs or "").lower()
    if "practice guideline" in s:               return 4
    if "reviewed by expert panel" in s:         return 3
    if "multiple submitters, no conflict" in s: return 2
    if "conflict" in s:                          return 1
    if "single submitter" in s:                  return 1
    return 0

def pick_gene(gf):
    for g in str(gf).split(";"):
        if g in PANEL_SET: return g
    return None

_p_missense = re.compile(r"p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}")
_c_token    = re.compile(r"(c\.[^\s()]+)")
def map_consequence(name):
    n = str(name); nl = n.lower(); ppart = n.split("(p.")[-1] if "(p." in n else ""
    if ("fs" in n) or ("ter)" in nl) or ("*" in ppart) or ("nonsense" in nl) or ("frameshift" in nl):
        return "truncating"
    if ("splice" in nl) or re.search(r"c\.\d+[+-]\d+", n):
        return "splice"
    if _p_missense.search(n) and "ter" not in nl:
        return "missense"
    if any(k in nl for k in ("del","ins","dup","delins")):
        return "inframe_indel"
    return "other"

def hgvs_c(name):
    m = _c_token.search(str(name)); return m.group(1) if m else ""

def load_snapshot(path, want_coords=False):
    if not os.path.exists(path):
        print(f"  WARNING: missing {os.path.basename(path)}"); return {}
    df = pd.read_csv(path, sep="\t", dtype=str, quoting=csv.QUOTE_NONE,
                     usecols=lambda c: c.lstrip("#") in NEEDED, on_bad_lines="skip")
    df.columns = [c.lstrip("#") for c in df.columns]
    out = {}
    for _, row in df.iterrows():
        g = pick_gene(row.get("GeneSymbol"))
        if g is None: continue
        vid = row["AlleleID"]
        try: nsub = int(row.get("NumberSubmitters"))
        except: nsub = 0
        if vid not in out:
            rec = dict(state=map_state(row.get("ClinicalSignificance")), gene=g,
                       star=map_star(row.get("ReviewStatus")), nsub=nsub,
                       cons=map_consequence(row.get("Name")), hgvs=hgvs_c(row.get("Name")))
            if want_coords and row.get("Assembly") == "GRCh38":
                rec.update(chrom=row.get("Chromosome",""), pos=row.get("PositionVCF",""),
                           ref=row.get("ReferenceAlleleVCF",""), alt=row.get("AlternateAlleleVCF",""),
                           rs=row.get("RS# (dbSNP)",""))
            out[vid] = rec
    return out

def main():
    print("Loading annual snapshots ...")
    snap = {}
    for y in YEARS:
        snap[y] = load_snapshot(SNAP[y], want_coords=(y == 2025))
        nv = sum(1 for v in snap[y].values() if v["state"] == "V")
        print(f"  {y}: variants={len(snap[y]):>7d}  VUS={nv:>6d}")
    if not any(snap.values()):
        sys.exit("No snapshots loaded. Run scripts/01_download_clinvar.sh first.")

    def st(vid, y):
        rec = snap.get(y, {}).get(vid)
        return "." if rec is None else (rec["state"] if rec["state"] else "O")

    # longitudinal matrix
    all_ids = set().union(*[set(snap[y]) for y in YEARS if snap[y]])
    rows = []
    for vid in all_ids:
        row = {"AlleleID": vid}; gene = None
        for y in YEARS:
            row[str(y)] = st(vid, y)
            if snap[y].get(vid): gene = snap[y][vid]["gene"]
        row["gene"] = gene; row["group"] = "BRCA1/2" if gene in BRCA else "non-BRCA"
        rows.append(row)
    long_df = pd.DataFrame(rows)
    long_df.to_csv(os.path.join(DATA, "longitudinal_matrix.csv"), index=False)
    print(f"Longitudinal matrix: {long_df.shape[0]} alleles x {len(YEARS)} snapshots")

    # incident cohort
    cohort, seen = [], set()
    for e in range(2016, 2026):
        for vid, rec in snap[e].items():
            if rec["state"] != "V" or vid in seen: continue
            if st(vid, e-1) in (".", "O"):
                seen.add(vid); gene = rec["gene"]
                t_event, etype, k = None, 0, 0
                for y in range(e+1, 2026):
                    k += 1; s = st(vid, y)
                    if   s == "P": t_event, etype = k, 1; break
                    elif s == "B": t_event, etype = k, 2; break
                    elif s in ("C",".","O"): t_event, etype = k, 0; break
                if t_event is None: t_event, etype = 2025 - e, 0
                if t_event == 0: continue
                cohort.append(dict(AlleleID=vid, gene=gene,
                    group="BRCA1/2" if gene in BRCA else "non-BRCA", core=gene in CORE,
                    entry_year=e, consequence=rec["cons"], hgvs=rec["hgvs"], star=rec["star"],
                    expert_panel=int(rec["star"] == 3), nsub=rec["nsub"],
                    time=t_event, event=etype))
    coh = pd.DataFrame(cohort)
    coh.to_csv(os.path.join(DATA, "incident_cohort.csv"), index=False)
    print(f"Incident VUS cohort: {len(coh)}  (BRCA1/2={int((coh.group=='BRCA1/2').sum())}, "
          f"non-BRCA={int((coh.group=='non-BRCA').sum())})")
    print(f"  events: upgrade={int((coh.event==1).sum())}, "
          f"downgrade={int((coh.event==2).sum())}, censored={int((coh.event==0).sum())}")

    # coordinate lookup (GRCh38, from 2025 snapshot) for gnomAD matching
    crows = []
    for vid, rec in snap[2025].items():
        if "chrom" in rec:
            crows.append(dict(AlleleID=vid, gene=rec["gene"], hgvs=rec["hgvs"],
                chrom=rec["chrom"], pos=rec["pos"], ref=rec["ref"], alt=rec["alt"], rs=rec["rs"]))
    pd.DataFrame(crows).to_csv(os.path.join(DATA, "allele_coords.csv"), index=False)
    print(f"Coordinate lookup: {len(crows)} GRCh38 alleles")

    # Markov long table
    code = {"V":1,"P":2,"B":3,"C":4}; mrows = []
    for _, row in long_df.iterrows():
        for y in YEARS:
            if row[str(y)] in code:
                mrows.append(dict(AlleleID=row["AlleleID"], year=y,
                                  state=code[row[str(y)]], gene=row["gene"], group=row["group"]))
    pd.DataFrame(mrows).sort_values(["AlleleID","year"]).to_csv(
        os.path.join(DATA, "markov_long.csv"), index=False)
    print("Markov long table written. Next: python3 scripts/03_analysis.py")

if __name__ == "__main__":
    main()
