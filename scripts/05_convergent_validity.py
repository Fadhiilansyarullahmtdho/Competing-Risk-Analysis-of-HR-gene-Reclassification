#!/usr/bin/env python3
"""
05_convergent_validity.py  (SAP v2.0 Section 5.6)
Two external-data convergent-validity checks:
  (A) BRCA1 upgraded/downgraded calls vs Findlay et al. (2018) saturation genome-editing
      functional map.
  (B) Benign-downgraded variants vs gnomAD v4 allele frequency > 1%.
Both report proportion concordant with a 95% Wilson confidence interval.

EXTERNAL DATA — two routes:
  - Automated: this script attempts to fetch the Findlay functional scores from MaveDB and
    gnomAD allele frequencies from the gnomAD GraphQL API.
  - Manual fallback: if a fetch fails, place the files in external/ as described below and
    re-run. The script will use them automatically.

    external/findlay_brca1.csv   columns: hgvs_c, func_class   (func_class in {FUNC, INT, LOF})
    external/gnomad_af.csv        columns: chrom, pos, ref, alt, af
"""
import os, sys, time, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data"); EXT = os.path.join(ROOT, "external")
SUPP = os.path.join(ROOT, "outputs", "supplementary"); os.makedirs(SUPP, exist_ok=True)
os.makedirs(EXT, exist_ok=True)

try:
    import requests
except Exception:
    requests = None

def wilson(k, n):
    if n == 0: return (np.nan, np.nan, np.nan)
    p = k/n; z = 1.96; d = 1+z*z/n
    c = (p+z*z/(2*n))/d; h = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return round(p,3), round(c-h,3), round(c+h,3)

# ───────────────────────── (A) Findlay BRCA1 ─────────────────────────
def load_findlay():
    man = os.path.join(EXT, "findlay_brca1.csv")
    if os.path.exists(man):
        print("  using external/findlay_brca1.csv"); return pd.read_csv(man, dtype=str)
    if requests is None:
        print("  requests not available; place external/findlay_brca1.csv manually."); return None
    # MaveDB score set for Findlay 2018 BRCA1 SGE
    url = "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000097-0-1/scores"
    try:
        print("  fetching Findlay scores from MaveDB ...")
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        from io import StringIO
        df = pd.read_csv(StringIO(r.text), dtype=str)
        # MaveDB columns vary; expect hgvs_nt/hgvs_pro + score + a class column if present
        df.to_csv(os.path.join(EXT, "findlay_brca1_raw.csv"), index=False)
        # derive func_class from functional score if explicit class absent
        score_col = next((c for c in df.columns if c.lower() in ("score","function.score","func.score")), None)
        cls_col = next((c for c in df.columns if "class" in c.lower()), None)
        out = pd.DataFrame()
        out["hgvs_c"] = df.get("hgvs_nt", df.get("hgvs_splice", pd.Series([""]*len(df))))
        if cls_col:
            out["func_class"] = df[cls_col].str.upper().str[:3].replace({"FUN":"FUNC","LOF":"LOF","INT":"INT"})
        elif score_col:
            s = pd.to_numeric(df[score_col], errors="coerce")
            out["func_class"] = np.where(s < -1.0, "LOF", np.where(s > -0.5, "FUNC", "INT"))
        else:
            print("  could not identify a class/score column; place external/findlay_brca1.csv manually.")
            return None
        out = out[out["hgvs_c"].astype(str).str.startswith("c.") | out["hgvs_c"].astype(str).str.contains("c\\.")]
        out.to_csv(os.path.join(EXT, "findlay_brca1.csv"), index=False)
        return out
    except Exception as e:
        print(f"  MaveDB fetch failed ({e}); place external/findlay_brca1.csv manually.")
        return None

def check_findlay():
    coh = pd.read_csv(os.path.join(DATA, "incident_cohort.csv"), dtype=str)
    b1 = coh[(coh.gene == "BRCA1") & (coh.event.isin(["1","2"]))].copy()
    if b1.empty:
        print("  no reclassified BRCA1 variants; skipping Findlay check."); return None
    fd = load_findlay()
    if fd is None: return None
    def norm_c(x):
        x = str(x)
        i = x.find("c.")
        return x[i:].split(" ")[0] if i >= 0 else x
    b1["c"] = b1["hgvs"].map(norm_c); fd["c"] = fd["hgvs_c"].map(norm_c)
    merged = b1.merge(fd[["c","func_class"]].drop_duplicates("c"), on="c", how="inner")
    if merged.empty:
        print("  no HGVS matches between cohort BRCA1 and Findlay; check notation."); return None
    # concordance: upgrade(1)<->LOF ; downgrade(2)<->FUNC
    merged["concordant"] = ((merged.event == "1") & (merged.func_class == "LOF")) | \
                           ((merged.event == "2") & (merged.func_class == "FUNC"))
    k = int(merged.concordant.sum()); n = len(merged)
    p, lo, hi = wilson(k, n)
    pd.DataFrame([dict(check="BRCA1 vs Findlay SGE", n_matched=n, n_concordant=k,
                       proportion=p, ci95_low=lo, ci95_high=hi)]).to_csv(
        os.path.join(SUPP, "tableS11_validity_findlay.csv"), index=False)
    print(f"  Findlay: {k}/{n} concordant = {p} [95% CI {lo}, {hi}]")
    return p

# ───────────────────────── (B) gnomAD AF ─────────────────────────
def gnomad_af_api(chrom, pos, ref, alt):
    if requests is None: return None
    vid = f"{chrom}-{pos}-{ref}-{alt}"
    q = """query($v:String!){variant(variantId:$v,dataset:gnomad_r4){genome{af}exome{af}}}"""
    try:
        r = requests.post("https://gnomad.broadinstitute.org/api",
                          json={"query": q, "variables": {"v": vid}}, timeout=30)
        d = r.json().get("data", {}).get("variant")
        if not d: return 0.0
        afs = [x.get("af") for x in (d.get("genome"), d.get("exome")) if x and x.get("af") is not None]
        return max(afs) if afs else 0.0
    except Exception:
        return None

def check_gnomad():
    coords_f = os.path.join(DATA, "allele_coords.csv")
    if not os.path.exists(coords_f):
        print("  allele_coords.csv missing; re-run 02_build_dataset.py."); return None
    coh = pd.read_csv(os.path.join(DATA, "incident_cohort.csv"), dtype=str)
    coords = pd.read_csv(coords_f, dtype=str)
    dg = coh[coh.event == "2"].merge(coords, on="AlleleID", how="inner")  # benign downgrades
    dg = dg[(dg.chrom.notna()) & (dg.pos.notna()) & (dg.ref.notna()) & (dg.alt.notna())]
    if dg.empty:
        print("  no coordinate-matched benign downgrades; skipping gnomAD check."); return None
    man = os.path.join(EXT, "gnomad_af.csv")
    af_lookup = {}
    if os.path.exists(man):
        g = pd.read_csv(man, dtype=str)
        for _, r in g.iterrows():
            af_lookup[(r.chrom, str(r.pos), r.ref, r.alt)] = float(r.af)
        print("  using external/gnomad_af.csv")
    rows = []
    for _, r in dg.iterrows():
        key = (r.chrom, str(r.pos), r.ref, r.alt)
        af = af_lookup.get(key)
        if af is None:
            af = gnomad_af_api(r.chrom, r.pos, r.ref, r.alt)
            time.sleep(0.2)        # be polite to the API
        rows.append(dict(AlleleID=r.AlleleID, af=(af if af is not None else np.nan)))
    res = pd.DataFrame(rows).dropna()
    if res.empty:
        print("  gnomAD returned no AF (API unreachable?); place external/gnomad_af.csv manually."); return None
    res["af_gt_1pct"] = res.af > 0.01
    k = int(res.af_gt_1pct.sum()); n = len(res)
    p, lo, hi = wilson(k, n)
    res.to_csv(os.path.join(SUPP, "tableS12_validity_gnomad_detail.csv"), index=False)
    pd.DataFrame([dict(check="benign downgrades vs gnomAD AF>1%", n=n, n_concordant=k,
                       proportion=p, ci95_low=lo, ci95_high=hi)]).to_csv(
        os.path.join(SUPP, "tableS12_validity_gnomad.csv"), index=False)
    print(f"  gnomAD: {k}/{n} benign downgrades with AF>1% = {p} [95% CI {lo}, {hi}]")
    return p

if __name__ == "__main__":
    print("Convergent-validity checks (SAP 5.6):")
    if requests is None:
        print("  NOTE: 'requests' not installed (pip install requests) — automated fetch disabled;")
        print("        place external/findlay_brca1.csv and external/gnomad_af.csv to run offline.")
    print("(A) Findlay BRCA1 SGE:");  check_findlay()
    print("(B) gnomAD v4 allele frequency:"); check_gnomad()
    print("Done. Validity tables in outputs/supplementary.")
