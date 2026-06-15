#!/usr/bin/env python3
"""
07_figure1_cohort_flow.py
Figure 1 — STROBE-style cohort-derivation flow (single panel).
Counts are recomputed from longitudinal_matrix.csv + incident_cohort.csv so they reconcile
to the analysed cohort. No accent rails; standardized terminology; exclusion reasons stated
in full academic form. Outputs vector PDF + EPS (fonts embedded) + 300-dpi PNG to
outputs/figures_formal/, and writes outputs/main/figure1_flow_numbers.csv.
"""
import os, sys, textwrap
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
MAIN = os.path.join(ROOT, "outputs", "main")
FIG  = os.path.join(ROOT, "outputs", "figures_formal")
for d in (MAIN, FIG): os.makedirs(d, exist_ok=True)
YEARS = list(range(2015, 2026))

NAVY="#13315C"; ACCENT="#0073C2"; TEAL="#2F6F7E"; TXT="#2B2B2B"
EXFILL="#F6F6F9"; EXEDGE="#C9C9D2"; EXRED="#8E3B3B"

def f(n): return f"{n:,}"
def wrap(s, w): return "\n".join(textwrap.wrap(s, w))

def compute_flow():
    lm = pd.read_csv(os.path.join(DATA, "longitudinal_matrix.csv"), dtype=str)
    coh = pd.read_csv(os.path.join(DATA, "incident_cohort.csv"))
    ycol = [str(y) for y in YEARS]
    N_total = len(lm)
    inscope = lm[ycol].isin(["V","P","B","C"]).any(axis=1)
    N_inscope = int(inscope.sum()); N_outscope = N_total - N_inscope
    ever_vus = int(lm[[str(y) for y in range(2016,2026)]].eq("V").any(axis=1).sum())
    N_never_vus = N_inscope - ever_vus
    states = lm.set_index("AlleleID")[ycol].to_dict("index")
    seen, n_incident, entered_last = set(), 0, 0
    for e in range(2016, 2026):
        for vid, row in states.items():
            if vid in seen or row[str(e)] != "V": continue
            if row[str(e-1)] in (".", "O"):
                seen.add(vid); t, k = None, 0
                for y in range(e+1, 2026):
                    k += 1; s = row[str(y)]
                    if s in ("P","B","C",".","O"): t = k; break
                if t is None: t = 2025 - e
                if t == 0: entered_last += 1
                else: n_incident += 1
    inc_raw = n_incident + entered_last
    flow = dict(total=N_total, excl_outscope=N_outscope, inscope=N_inscope,
                excl_never_vus=N_never_vus, ever_vus=ever_vus,
                excl_prevalent=ever_vus-inc_raw, incident_raw=inc_raw,
                excl_entered_last=entered_last, final=len(coh),
                brca=int((coh.group=="BRCA1/2").sum()), nonbrca=int((coh.group=="non-BRCA").sum()))
    pd.DataFrame([flow]).T.rename(columns={0:"n"}).to_csv(os.path.join(MAIN,"figure1_flow_numbers.csv"))
    return flow

def stat_box(ax, x, y, w, h, number, label, accent, fill="white", num_size=15, num_color=NAVY):
    p = FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0.004,rounding_size=0.016",
                       fc=fill, ec=accent, lw=1.3); p.set_clip_on(False)
    p.set_path_effects([pe.withSimplePatchShadow(offset=(1.5,-1.7), alpha=0.14, shadow_rgbFace="#7a7a7a")])
    ax.add_patch(p)
    tx = x - w/2 + 0.035
    ax.text(tx, y+h*0.26, number, ha="left", va="center", fontsize=num_size, fontweight="bold",
            color=num_color, clip_on=False)
    ax.text(tx, y-h*0.20, label, ha="left", va="center", fontsize=8.0, color=TXT,
            linespacing=1.26, clip_on=False)

def excl_box(ax, x, y, w, h, n, reason):
    p = FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0.004,rounding_size=0.013",
                       fc=EXFILL, ec=EXEDGE, lw=1.0); p.set_clip_on(False)
    p.set_path_effects([pe.withSimplePatchShadow(offset=(1.0,-1.1), alpha=0.09, shadow_rgbFace="#9a9a9a")])
    ax.add_patch(p)
    tx = x - w/2 + 0.028
    ax.text(tx, y+h*0.32, f"Excluded (n = {f(n)})", ha="left", va="center",
            fontsize=8.4, fontweight="bold", color=EXRED, clip_on=False)
    ax.text(tx, y-h*0.16, reason, ha="left", va="center", fontsize=7.6, color="#555555",
            linespacing=1.26, clip_on=False)

def draw(flow):
    fig, ax = plt.subplots(figsize=(10.0, 9.4))
    ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis("off")
    cx, ex = 0.27, 0.74
    W, H = 0.46, 0.120
    EW, EH = 0.44, 0.128
    ys = [0.95, 0.765, 0.58, 0.395, 0.21]
    main = [
        (f(flow['total']),  wrap("unique variants (AlleleID) in 15 homologous-recombination panel genes; ClinVar archival releases, December 2015\u2013December 2025", 44), NAVY, "white", 15),
        (f(flow['inscope']),wrap("variants with an in-scope germline classification (uncertain significance, pathogenic/likely pathogenic, benign/likely benign, or conflicting interpretations)", 44), NAVY, "white", 15),
        (f(flow['ever_vus']),wrap("variants classified as of uncertain significance at least once during the 2016\u20132025 ascertainment window", 44), NAVY, "white", 15),
        (f(flow['incident_raw']),wrap("incident VUS (first uncertain classification, with no prior in-scope germline classification)", 44), NAVY, "white", 15),
        (f(flow['final']),  "incident VUS included in the analysis", ACCENT, "#E9F2FB", 17),
    ]
    for y,(num,lab,acc,fill,ns) in zip(ys, main):
        stat_box(ax, cx, y, W, H, num, lab, accent=acc, fill=fill, num_size=ns,
                 num_color=ACCENT if acc==ACCENT else NAVY)
    for i in range(len(ys)-1):
        ax.add_patch(FancyArrowPatch((cx, ys[i]-H/2), (cx, ys[i+1]+H/2),
            arrowstyle="-|>", mutation_scale=13, lw=1.6, color=NAVY))

    excl = [
        ((ys[0]+ys[1])/2, flow['excl_outscope'],
         wrap("records carrying only out-of-scope germline assertions (risk factor, association, drug response, protective, or other), with no pathogenic, benign, uncertain, or conflicting classification at any snapshot", 46)),
        ((ys[1]+ys[2])/2, flow['excl_never_vus'],
         wrap("variants never assigned an uncertain-significance classification during the 2016\u20132025 ascertainment window", 46)),
        ((ys[2]+ys[3])/2, flow['excl_prevalent'],
         wrap("prevalent VUS already classified as uncertain before the start of the ascertainment window (left-truncated)", 46)),
        ((ys[3]+ys[4])/2, flow['excl_entered_last'],
         wrap("incident VUS first observed at the final (December 2025) snapshot, providing no follow-up interval for time-to-event analysis", 46)),
    ]
    for y, n, reason in excl:
        ax.plot([cx, ex-EW/2], [y, y], color="#B5B5BE", lw=1.3, zorder=1, clip_on=False)
        ax.add_patch(FancyArrowPatch((ex-EW/2-0.001, y), (ex-EW/2, y),
            arrowstyle="-|>", mutation_scale=10, lw=1.3, color="#B5B5BE"))
        excl_box(ax, ex, y, EW, EH, n, reason)

    gy = ys[-1] - 0.150
    groups = [(0.16, "BRCA1/2", flow["brca"], ACCENT), (0.42, "Non-BRCA HRD genes", flow["nonbrca"], TEAL)]
    ax.add_patch(FancyArrowPatch((cx, ys[-1]-H/2), (cx, gy+0.078), arrowstyle="-", lw=1.6, color=NAVY))
    for gx, lab, n, acc in groups:
        ax.plot([cx, gx], [gy+0.078, gy+0.078], color=NAVY, lw=1.6, clip_on=False)
        ax.add_patch(FancyArrowPatch((gx, gy+0.078), (gx, gy+0.042),
            arrowstyle="-|>", mutation_scale=12, lw=1.6, color=NAVY))
        stat_box(ax, gx, gy, 0.27, 0.082, f(n), lab+"\nincident VUS", accent=acc, num_size=13)

    for ext in ("pdf","eps","png"):
        fig.savefig(os.path.join(FIG, f"Fig1_cohort_flow.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    if not os.path.exists(os.path.join(DATA, "longitudinal_matrix.csv")):
        sys.exit("Missing data/. Run 02_build_dataset.py first.")
    flow = compute_flow()
    draw(flow)
    print("Figure 1 flow counts:")
    for k, v in flow.items(): print(f"  {k:18s} {v:,}")
    print("\nWrote outputs/figures_formal/Fig1_cohort_flow.{pdf,eps,png}")
