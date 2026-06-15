#!/usr/bin/env python3
"""
02b_build_quarterly.py — build a quarterly incident-VUS cohort for SA7
(interval-censoring sensitivity). Reads data/quarterly/vs_YYYY-MM.tsv from step 01b.
Time is measured in quarters; 5-year horizon = 20 quarters.
"""
import os, csv, re, sys, glob
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
QDIR = os.path.join(ROOT, "data", "quarterly")
PANEL_SET = {"BRCA1","BRCA2","PALB2","ATM","CHEK2","RAD51C","RAD51D","BARD1",
             "BRIP1","NBN","RAD51B","RAD54L","CDK12","FANCL","PPP2R2A"}
BRCA = {"BRCA1","BRCA2"}
NEEDED = ["GeneSymbol","ClinicalSignificance","AlleleID"]

def map_state(cs):
    s=(cs or "").lower()
    if "conflict" in s: return "C"
    if "pathogenic" in s: return "P"
    if "benign" in s: return "B"
    if "uncertain significance" in s: return "V"
    return None
def pick_gene(gf):
    for g in str(gf).split(";"):
        if g in PANEL_SET: return g
    return None

def main():
    files = sorted(glob.glob(os.path.join(QDIR, "vs_*.tsv")))
    if not files:
        sys.exit("No quarterly snapshots. Run scripts/01b_download_quarterly.sh first.")
    periods = []
    for f in files:
        m = re.search(r"vs_(\d{4})-(\d{2})\.tsv", f)
        if not m: continue
        y, mo = int(m.group(1)), int(m.group(2))
        periods.append((y*4 + (mo-1)//3, f))      # quarter index
    periods.sort()
    qidx = [q for q,_ in periods]
    snap = {}
    for q, f in periods:
        df = pd.read_csv(f, sep="\t", dtype=str, quoting=csv.QUOTE_NONE,
                         usecols=lambda c: c.lstrip("#") in NEEDED, on_bad_lines="skip")
        df.columns=[c.lstrip("#") for c in df.columns]
        d={}
        for gs,cs,vid in zip(df["GeneSymbol"],df["ClinicalSignificance"],df["AlleleID"]):
            g=pick_gene(gs)
            if g and vid not in d: d[vid]=(map_state(cs),g)
        snap[q]=d
        print(f"  quarter {q}: {len(d)} variants")
    def st(vid,q):
        r=snap.get(q,{}).get(vid)
        return "." if r is None else (r[0] if r[0] else "O")
    qmin,qmax=min(qidx),max(qidx)
    cohort,seen=[],set()
    for e in qidx:
        if e==qmin: continue
        for vid,(state,gene) in snap[e].items():
            if state!="V" or vid in seen: continue
            prevq=max([q for q in qidx if q<e], default=None)
            if prevq is None: continue
            if st(vid,prevq) in (".","O"):
                seen.add(vid); t_event,etype=None,0; k=0
                future=[q for q in qidx if q>e]
                for q in future:
                    k+=1; s=st(vid,q)
                    if s=="P": t_event,etype=k,1; break
                    elif s=="B": t_event,etype=k,2; break
                    elif s in ("C",".","O"): t_event,etype=k,0; break
                if t_event is None: t_event,etype=len(future),0
                if t_event==0: continue
                cohort.append(dict(AlleleID=vid,gene=gene,
                    group="BRCA1/2" if gene in BRCA else "non-BRCA",
                    time_q=t_event,event=etype))
    coh=pd.DataFrame(cohort)
    coh.to_csv(os.path.join(ROOT,"data","incident_cohort_quarterly.csv"),index=False)
    print(f"Quarterly incident cohort: {len(coh)} (time in quarters; 5y = 20 quarters)")

if __name__=="__main__":
    main()
