#!/usr/bin/env python3
"""
03_analysis.py — full Python analysis per SAP v2.0.
Produces: descriptive (Table 1), CIF per group AND per gene (O1), H2 contrast with
bootstrap (O2), Model 1 discrete-time competing risks with cluster-robust inference
(O3/H3/H4), actionability (O5), Model 4 conflicting-classification trend GLMs (O6),
Sankey/alluvial transition figure, and sensitivity analyses SA1-SA5 + SA7.
Gray's test (H2 corroboration), Model 2 hierarchical, Model 3 Markov, SA6 are in the R step.
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
MAIN = os.path.join(ROOT, "outputs", "main")
SUPP = os.path.join(ROOT, "outputs", "supplementary")
for d in (MAIN, SUPP): os.makedirs(d, exist_ok=True)

PANEL = ["BRCA1","BRCA2","PALB2","ATM","CHEK2","RAD51C","RAD51D","BARD1",
         "BRIP1","NBN","RAD51B","RAD54L","CDK12","FANCL","PPP2R2A"]
BRCA = {"BRCA1","BRCA2"}; CORE = {"BRCA1","BRCA2","PALB2","RAD51C","RAD51D"}
PARP = {"BRCA1","BRCA2","PALB2","ATM","CDK12"}
YEARS = list(range(2015, 2026)); SEED = 20260614
BOOTSTRAP_B = 2000          # SAP-specified; clusters on AlleleID for the CIF estimand
rng = np.random.default_rng(SEED)
BLUE, ORANGE = "#1F4E8C", "#B5651D"

def savefig(fig, folder, name):
    fig.savefig(os.path.join(folder, name+".png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(folder, name+".pdf"), bbox_inches="tight"); plt.close(fig)

coh = pd.read_csv(os.path.join(DATA, "incident_cohort.csv"))
long_df = pd.read_csv(os.path.join(DATA, "longitudinal_matrix.csv"),
                      dtype={str(y): str for y in YEARS})

# ───────── competing-risks CIF ─────────
def cif(time, event, K=9):
    time = np.asarray(time); event = np.asarray(event); S = 1.0
    up = np.zeros(K+1); dn = np.zeros(K+1)
    for k in range(1, K+1):
        n = np.sum(time >= k)
        if n == 0: up[k]=up[k-1]; dn[k]=dn[k-1]; continue
        hu = np.sum((time==k)&(event==1))/n; hd = np.sum((time==k)&(event==2))/n
        up[k]=up[k-1]+hu*S; dn[k]=dn[k-1]+hd*S; S*=(1-hu-hd)
    return up, dn
def cif_any5(sub):
    u,d = cif(sub["time"].values, sub["event"].values, 5); return u[5]+d[5]

# ───────── Table 1 ─────────
def t1row(g):
    s = coh[coh.gene==g]
    return dict(gene=g, n_incident_VUS=len(s),
                median_nsub=int(s.nsub.median()) if len(s) else 0,
                pct_expert_panel=round(100*s.expert_panel.mean(),1) if len(s) else 0.0,
                pct_missense=round(100*(s.consequence=="missense").mean(),1) if len(s) else 0.0,
                upgrades=int((s.event==1).sum()), downgrades=int((s.event==2).sum()))
t1 = pd.DataFrame([t1row(g) for g in PANEL])
t1.loc["TOTAL"] = ["TOTAL", t1.n_incident_VUS.sum(), "", "", "",
                   t1.upgrades.sum(), t1.downgrades.sum()]
t1.to_csv(os.path.join(MAIN, "table1_cohort_description.csv"), index=False)
print("Table 1 written.")

# ───────── Fig 2 + Table 2 + H2 bootstrap (O1/O2) ─────────
groups = {"BRCA1/2": coh[coh.group=="BRCA1/2"], "non-BRCA": coh[coh.group=="non-BRCA"]}
K = 9; cifs = {g: cif(s.time.values, s.event.values, K) for g,s in groups.items()}
fig, ax = plt.subplots(figsize=(7.5,5)); ks = np.arange(0,K+1)
for g,s in groups.items():
    u,d = cifs[g]; c = BLUE if g=="BRCA1/2" else ORANGE
    ax.step(ks,u*100,where="post",color=c,lw=2.3,label=f"{g} — upgrade→P/LP")
    ax.step(ks,d*100,where="post",color=c,lw=2.3,ls="--",label=f"{g} — downgrade→B/LB")
ax.axvline(5,color="0.85",lw=1,zorder=0)
ax.set_xlabel("Years since variant entered as VUS")
ax.set_ylabel("Cumulative incidence of reclassification (%)")
ax.set_title("First-passage reclassification of HRD-gene VUS")
ax.legend(frameon=False,fontsize=8.5); ax.spines[["top","right"]].set_visible(False)
ax.set_xlim(0,K); ax.set_ylim(bottom=0); savefig(fig, MAIN, "fig2_cif_brca_vs_nonbrca")
print("Figure 2 written.")

def boot_diff(B=BOOTSTRAP_B):
    a = groups["BRCA1/2"].reset_index(drop=True); b = groups["non-BRCA"].reset_index(drop=True)
    out = np.empty(B)
    for i in range(B):
        out[i] = cif_any5(a.iloc[rng.integers(0,len(a),len(a))]) - \
                 cif_any5(b.iloc[rng.integers(0,len(b),len(b))])
    return out
brca5, non5 = cif_any5(groups["BRCA1/2"]), cif_any5(groups["non-BRCA"])
bd = boot_diff(); ci = np.percentile(bd, [2.5, 97.5])
rows2 = []
for g in groups:
    u,d = cif(groups[g].time.values, groups[g].event.values, 5)
    rows2.append(dict(group=g, n=len(groups[g]), cif5_upgrade_pct=round(u[5]*100,2),
                      cif5_downgrade_pct=round(d[5]*100,2), cif5_any_pct=round((u[5]+d[5])*100,2)))
t2 = pd.DataFrame(rows2)
t2.loc["contrast"] = ["BRCA1/2 - non-BRCA","","","",
    f"diff={round((brca5-non5)*100,2)} pp [95% CI {round(ci[0]*100,2)}, {round(ci[1]*100,2)}]"]
t2.to_csv(os.path.join(MAIN, "table2_5yr_cif_by_group.csv"), index=False)
print(f"Table 2 written. H2: BRCA {brca5*100:.1f}% vs non-BRCA {non5*100:.1f}% "
      f"(diff {(brca5-non5)*100:+.1f} pp, 95% CI {ci[0]*100:.1f}..{ci[1]*100:.1f}). "
      f"Gray's test -> run R step 04.")

# ───────── Per-gene CIF (O1) ─────────
pg_rows = []; fig, ax = plt.subplots(figsize=(8,5))
for g in PANEL:
    s = coh[coh.gene==g]
    if len(s) < 50:
        pg_rows.append(dict(gene=g, n=len(s), cif5_any_pct="suppressed(<50)")); continue
    u,d = cif(s.time.values, s.event.values, 5)
    pg_rows.append(dict(gene=g, n=len(s), cif5_any_pct=round((u[5]+d[5])*100,2)))
    uu,dd = cif(s.time.values, s.event.values, K)
    ax.step(np.arange(0,K+1),(uu+dd)*100,where="post",
            color=BLUE if g in BRCA else ORANGE, lw=1.6, alpha=0.9,
            label=g if g in BRCA else None)
ax.set_xlabel("Years since VUS entry"); ax.set_ylabel("CIF any reclassification (%)")
ax.set_title("Per-gene cumulative incidence (genes with ≥50 incident VUS)")
ax.spines[["top","right"]].set_visible(False); ax.set_xlim(0,K); ax.set_ylim(bottom=0)
savefig(fig, SUPP, "figS5_cif_per_gene")
pd.DataFrame(pg_rows).to_csv(os.path.join(SUPP,"tableS7_cif_per_gene.csv"), index=False)
print("Per-gene CIF (Fig S5, Table S7) written.")

# ───────── Model 1: discrete-time competing risks, cluster-robust (O3/H3/H4) ─────────
def model1():
    try:
        import statsmodels.formula.api as smf
        from statsmodels.stats.multitest import multipletests
        from scipy.stats import norm
    except Exception as e:
        print(f"  [skip Model 1] {e}"); return
    recs = []
    for _, v in coh.iterrows():
        T = int(v.time)
        for t in range(1, T+1):
            y = v.event if (t==T and v.event in (1,2)) else 0
            recs.append(dict(allele=v.AlleleID, t=t, y=int(y), group=v.group,
                consequence=v.consequence, star=v.star,
                lognsub=float(np.log1p(min(int(v.nsub),50))),
                expert_panel=int(v.expert_panel), entry_c=int(v.entry_year)-2016))
    pe = pd.DataFrame(recs)
    # --- expert_panel separation diagnosis (Deviation D5) ---
    # Quasi-complete separation arises when a covariate stratum contains ~0 events,
    # forcing the MLE to +/-inf (HR -> 0 with [0,0] CI). Detect it and, if present,
    # report expert_panel descriptively and drop it from the regression.
    ep = coh[coh.expert_panel == 1]; epn = len(ep)
    ep_up = int((ep.event == 1).sum()); ep_dn = int((ep.event == 2).sum())
    noep = coh[coh.expert_panel == 0]
    desc = pd.DataFrame([
        dict(stratum="expert_panel=1 (3-star)", n=epn, upgrades=ep_up, downgrades=ep_dn,
             reclass_rate_pct=round(100*(ep_up+ep_dn)/epn,3) if epn else 0),
        dict(stratum="expert_panel=0", n=len(noep), upgrades=int((noep.event==1).sum()),
             downgrades=int((noep.event==2).sum()),
             reclass_rate_pct=round(100*((noep.event!=0).sum())/len(noep),3) if len(noep) else 0),
    ])
    desc.to_csv(os.path.join(SUPP, "tableS13_expert_panel_descriptive.csv"), index=False)
    separated = (ep_up == 0) or (ep_dn == 0)
    if separated:
        print(f"  expert_panel separation detected (n={epn}, upgrades={ep_up}, "
              f"downgrades={ep_dn}); dropping from Model 1, reporting descriptively "
              f"(tableS13). Log as Deviation D5.")
    # Deviation D4: submitter count near-degenerate (median 1) -> modelled as log1p linear.
    ep_term = "" if separated else " + expert_panel"
    base = ("y ~ bs(t, df=4) + C(group, Treatment('non-BRCA')) "
            "+ C(consequence, Treatment('missense')) + star" + ep_term + " + entry_c")
    f_full = base + " + lognsub"
    def try_fit(formula, cluster):
        try:
            kw = {"cov_type":"cluster","cov_kwds":{"groups":pe["allele"]}} if cluster else {}
            fit = smf.mnlogit(formula, data=pe).fit(disp=False, maxiter=300, **kw)
        except Exception as e:
            return None, f"error: {e}"
        if not np.all(np.isfinite(np.asarray(fit.params.values, dtype=float))):
            return None, "non-finite params"
        return fit, "ok"
    fit = None
    for formula, cl, lbl in [(f_full, True, "full + cluster-robust"),
                             (f_full, False, "full + default SE"),
                             (base,  True, "no-submitter + cluster-robust"),
                             (base,  False, "no-submitter + default SE")]:
        fit, msg = try_fit(formula, cl)
        if fit is not None:
            print(f"  Model 1 fit ({lbl})."); break
        print(f"  Model 1 attempt [{lbl}]: {msg}")
    if fit is None:
        print("  [skip Model 1] all fit configurations failed."); return
    params, bse = fit.params, fit.bse
    cols = list(params.columns); cmap = {}
    if cols: cmap[cols[0]]="upgrade"
    if len(cols)>1: cmap[cols[1]]="downgrade"
    keep = [c for c in params.index if not c.startswith("bs(") and c!="Intercept"]
    out = []
    for col in cols:
        for term in keep:
            b=params.loc[term,col]; se=bse.loc[term,col]
            z=b/se if se else np.nan; p=2*(1-norm.cdf(abs(z))) if se else np.nan
            out.append(dict(cause=cmap.get(col,str(col)), term=term, HR=round(np.exp(b),3),
                lo=round(np.exp(b-1.96*se),3), hi=round(np.exp(b+1.96*se),3), p=p))
    res = pd.DataFrame(out)
    for c in res.cause.unique():
        m_=res.cause==c; res.loc[m_,"p_fdr"]=multipletests(res.loc[m_,"p"],method="fdr_bh")[1]
    res.p=res.p.round(4); res.p_fdr=res.p_fdr.round(4)
    res.to_csv(os.path.join(MAIN,"table3_hazard_ratios.csv"), index=False)
    fig, axes = plt.subplots(1,2,figsize=(11,5),sharey=True)
    for axx,c in zip(axes,["upgrade","downgrade"]):
        sub=res[res.cause==c].reset_index(drop=True); yy=np.arange(len(sub))
        axx.errorbar(sub.HR,yy,xerr=[sub.HR-sub.lo,sub.hi-sub.HR],fmt="o",
                     color=BLUE,ecolor="0.5",capsize=3)
        axx.axvline(1,color="0.7",ls="--",lw=1); axx.set_yticks(yy)
        axx.set_yticklabels(sub.term,fontsize=8); axx.set_xscale("log")
        axx.set_title(f"{c} (V→{'P/LP' if c=='upgrade' else 'B/LB'})")
        axx.set_xlabel("Cause-specific hazard ratio (log)")
        axx.spines[["top","right"]].set_visible(False)
    fig.suptitle("Model 1 — predictors of reclassification (H3, H4)")
    savefig(fig, MAIN, "fig3_forest_hazard_ratios")
    print("Table 3 + Figure 3 (Model 1) written.")
model1()

# ───────── Actionability (O5) ─────────
up = coh[coh.event==1].copy(); up["upgrade_year"]=up.entry_year+up.time
up["parp"]=up.gene.isin(PARP)
act = (up[up.parp].groupby("upgrade_year").size()
       .reindex(range(2017,2026),fill_value=0).rename("parp_eligible_upgrades").reset_index())
act["cumulative"]=act.parp_eligible_upgrades.cumsum()
act.to_csv(os.path.join(SUPP,"tableS3_actionability_annual.csv"), index=False)
fig,ax=plt.subplots(figsize=(7.5,4.5))
ax.bar(act.upgrade_year,act.parp_eligible_upgrades,color=BLUE,width=0.7)
ax.set_xlabel("Calendar year of upgrade"); ax.set_ylabel("Newly PARP-eligible upgrades")
ax.set_title("Reclassification expands the PARP-eligible pool (O5)")
ax.spines[["top","right"]].set_visible(False); savefig(fig, MAIN, "fig4_actionability")
print("Figure 4 + Table S3 (actionability) written.")

# ───────── Model 4: conflicting-classification trends (O6) ─────────
def model4():
    try:
        import statsmodels.api as sm
        import statsmodels.formula.api as smf
        from patsy import dmatrix
    except Exception as e:
        print(f"  [skip Model 4] {e}"); return
    # per gene-year counts
    rows=[]
    for g in PANEL:
        sub=long_df[long_df.gene==g]
        prev=None
        for y in YEARS:
            col=sub[str(y)]
            total=int(col.isin(["V","P","B","C"]).sum())
            conf=int((col=="C").sum())
            new_conf=0
            if prev is not None:
                new_conf=int(((col=="C") & (prev!="C")).sum())
            rows.append(dict(gene=g,year=y,total=total,conf=conf,new_conf=new_conf))
            prev=col.values
    gy=pd.DataFrame(rows); gy["year_c"]=gy.year-2015
    gy.to_csv(os.path.join(SUPP,"tableS8_conflicting_by_gene_year.csv"),index=False)
    # pooled binomial GLM: conflicting prevalence ~ spline(year)
    pooled=gy.groupby("year",as_index=False).agg(total=("total","sum"),
            conf=("conf","sum"),new_conf=("new_conf","sum")); pooled["year_c"]=pooled.year-2015
    trend_rows=[]
    try:
        X=dmatrix("bs(year_c,df=3)",pooled,return_type="dataframe")
        m=sm.GLM(pooled[["conf"]].assign(fail=pooled.total-pooled.conf).values,
                 X, family=sm.families.Binomial()).fit()
        m0=sm.GLM(pooled[["conf"]].assign(fail=pooled.total-pooled.conf).values,
                  np.ones((len(pooled),1)), family=sm.families.Binomial()).fit()
        lr=2*(m.llf-m0.llf); from scipy.stats import chi2
        p_trend=1-chi2.cdf(lr, X.shape[1]-1)
        trend_rows.append(dict(model="pooled_conflicting_prevalence_binomial",
                               lr_stat=round(lr,2), p_trend=round(p_trend,4)))
    except Exception as e:
        trend_rows.append(dict(model="pooled_binomial",lr_stat="err",p_trend=str(e)[:40]))
    # pooled incidence of new conflicting: Poisson vs NegBin (overdispersion rule)
    try:
        Xc=dmatrix("bs(year_c,df=3)",pooled,return_type="dataframe")
        off=np.log(pooled.total.replace(0,1).values)
        pois=sm.GLM(pooled.new_conf.values,Xc,family=sm.families.Poisson(),offset=off).fit()
        # overdispersion check
        pearson=pois.pearson_chi2/pois.df_resid
        used="Poisson" if pearson<=1.5 else "NegativeBinomial"
        if used=="NegativeBinomial":
            nb=sm.GLM(pooled.new_conf.values,Xc,family=sm.families.NegativeBinomial(),offset=off).fit()
        trend_rows.append(dict(model=f"pooled_new_conflicting_incidence_{used}",
                               lr_stat=round(pearson,2),p_trend="see figure"))
    except Exception as e:
        trend_rows.append(dict(model="pooled_incidence",lr_stat="err",p_trend=str(e)[:40]))
    pd.DataFrame(trend_rows).to_csv(os.path.join(SUPP,"tableS9_trend_models.csv"),index=False)
    # figure: pooled conflicting prevalence over time
    fig,ax=plt.subplots(figsize=(7.5,4.5))
    ax.plot(pooled.year, 100*pooled.conf/pooled.total.replace(0,np.nan),
            "o-",color=BLUE,lw=2)
    ax.set_xlabel("December snapshot"); ax.set_ylabel("Conflicting classifications (%)")
    ax.set_title("Trend in conflicting classifications, HRD panel (O6)")
    ax.spines[["top","right"]].set_visible(False); savefig(fig, SUPP, "figS6_conflicting_trend")
    print("Model 4 (Table S8, S9, Fig S6) written.")
model4()

# ───────── Sankey / alluvial of one-step transitions ─────────
def alluvial():
    states=["V","P","B","C"]; col={"V":"#E1A100","P":"#C0392B","B":"#2E7D32","C":"#7F8C8D"}
    M=pd.DataFrame(0,index=states,columns=states,dtype=float)
    for i in range(len(YEARS)-1):
        a=long_df[str(YEARS[i])]; b=long_df[str(YEARS[i+1])]
        for s1 in states:
            for s2 in states:
                M.loc[s1,s2]+=int(((a==s1)&(b==s2)).sum())
    M.to_csv(os.path.join(SUPP,"tableS10_transition_counts.csv"))
    rowsum=M.sum(axis=1).replace(0,1)
    fig,ax=plt.subplots(figsize=(7,6)); gap=0.5
    left_tot=M.sum(axis=1).sum()
    # left stacked
    y=0; left_pos={}
    for s in states:
        h=M.loc[s].sum(); left_pos[s]=(y,y+h); y+=h+gap*left_tot*0.01
    y=0; right_pos={}
    for s in states:
        h=M[s].sum(); right_pos[s]=(y,y+h); y+=h+gap*left_tot*0.01
    # draw bands
    lcur={s:left_pos[s][0] for s in states}; rcur={s:right_pos[s][0] for s in states}
    for s1 in states:
        for s2 in states:
            w=M.loc[s1,s2]
            if w<=0: continue
            l0=lcur[s1]; l1=l0+w; r0=rcur[s2]; r1=r0+w
            lcur[s1]=l1; rcur[s2]=r1
            poly=Polygon([(0,l0),(0,l1),(1,r1),(1,r0)],closed=True,
                         facecolor=col[s1],alpha=0.45,edgecolor="none")
            ax.add_patch(poly)
    for s in states:
        ax.add_patch(Polygon([(-0.03,left_pos[s][0]),(-0.03,left_pos[s][1]),
                              (0,left_pos[s][1]),(0,left_pos[s][0])],facecolor=col[s]))
        ax.add_patch(Polygon([(1,right_pos[s][0]),(1,right_pos[s][1]),
                              (1.03,right_pos[s][1]),(1.03,right_pos[s][0])],facecolor=col[s]))
        ax.text(-0.06,np.mean(left_pos[s]),s,ha="right",va="center",fontsize=11,color=col[s])
        ax.text(1.06,np.mean(right_pos[s]),s,ha="left",va="center",fontsize=11,color=col[s])
    ax.set_xlim(-0.25,1.25); ax.set_ylim(0,max(y,1)); ax.axis("off")
    ax.set_title("One-step state transitions (aggregated across snapshots)\nleft = from, right = to")
    savefig(fig, SUPP, "figS2_alluvial_transitions")
    print("Sankey/alluvial (Fig S2, Table S10) written.")
alluvial()

# ───────── Supplementary composition + incident-by-gene ─────────
comp=pd.DataFrame([{s:int((long_df[str(y)]==s).sum()) for s in ["V","P","B","C"]} for y in YEARS],index=YEARS)
comp.to_csv(os.path.join(SUPP,"tableS1_state_composition_by_year.csv"))
fig,ax=plt.subplots(figsize=(8,4.5))
colors={"V":"#E1A100","P":"#C0392B","B":"#2E7D32","C":"#7F8C8D"}
labels={"V":"Uncertain","P":"Pathogenic/LP","B":"Benign/LB","C":"Conflicting"}
bottom=np.zeros(len(YEARS))
for s in ["P","V","C","B"]:
    ax.bar(YEARS,comp[s],bottom=bottom,color=colors[s],label=labels[s],width=0.7); bottom+=comp[s].values
ax.set_xlabel("December snapshot"); ax.set_ylabel("Number of variants")
ax.set_title("ClinVar classification composition, 15 HRD genes")
ax.legend(frameon=False,fontsize=9); ax.spines[["top","right"]].set_visible(False)
savefig(fig, SUPP, "figS1_state_composition")
byg=coh.groupby("gene").size().reindex(PANEL,fill_value=0).sort_values()
fig,ax=plt.subplots(figsize=(8,4.5))
ax.barh(byg.index,byg.values,color=[BLUE if g in BRCA else ORANGE for g in byg.index])
ax.set_xlabel("Incident VUS (2016–2025)"); ax.set_title("Incident VUS by gene")
ax.spines[["top","right"]].set_visible(False); savefig(fig, SUPP, "figS3_incident_by_gene")
print("Supplementary Fig S1, S3, Table S1 written.")

# ───────── Sensitivity SA1-SA5 + SA7 ─────────
def derive_from_matrix(entry_fixed=None, incident_only=True, conflicting_as_event=False):
    out=[]
    for _,row in long_df.iterrows():
        states={y:row[str(y)] for y in YEARS}
        entries=[entry_fixed] if entry_fixed else range(2016,2026)
        for e in entries:
            if states.get(e)!="V": continue
            if incident_only and entry_fixed is None and states.get(e-1,".") not in (".","O"): continue
            t,et,k=None,0,0
            for y in range(e+1,2026):
                k+=1; s=states.get(y,".")
                if s=="P": t,et=k,1; break
                elif s=="B": t,et=k,2; break
                elif s=="C": t,et=(k,3) if conflicting_as_event else (k,0); break
                elif s in (".","O"): t,et=k,0; break
            if t is None: t,et=2025-e,0
            if t==0: continue
            out.append(dict(gene=row["gene"],group=row["group"],time=t,event=et))
            if entry_fixed is None: break
    return pd.DataFrame(out)
def gdiff(df):
    a=df[df.group=="BRCA1/2"]; b=df[df.group=="non-BRCA"]
    return round(cif_any5(a)*100,2), round(cif_any5(b)*100,2), round((cif_any5(a)-cif_any5(b))*100,2)
sens=[]
sens.append(["Primary (incident cohort)",*gdiff(coh)])
sens.append(["SA2 core subset",*gdiff(coh[coh.core])])
sens.append(["SA4 >=1 star at entry",*gdiff(coh[coh.star>=1])])
sens.append(["SA5 non-BRCA only (5y any)",round(cif_any5(coh[coh.group=='non-BRCA'])*100,2),"",""])
try: sens.append(["SA1 prevalent cohort (from 2015)",*gdiff(derive_from_matrix(entry_fixed=2015,incident_only=False))])
except Exception as e: sens.append(["SA1 prevalent",f"err:{str(e)[:20]}","",""])
try: sens.append(["SA3 conflicting as competing event",*gdiff(derive_from_matrix(conflicting_as_event=True))])
except Exception as e: sens.append(["SA3",f"err:{str(e)[:20]}","",""])
# SA7 quarterly
qpath=os.path.join(DATA,"incident_cohort_quarterly.csv")
if os.path.exists(qpath):
    qc=pd.read_csv(qpath)
    def cifq5(s):
        u,d=cif(s.time_q.values,s.event.values,20); return u[20]+d[20]   # 20 quarters = 5y
    a=qc[qc.group=="BRCA1/2"]; b=qc[qc.group=="non-BRCA"]
    sens.append(["SA7 quarterly snapshots (5y=20q)",round(cifq5(a)*100,2),
                 round(cifq5(b)*100,2),round((cifq5(a)-cifq5(b))*100,2)])
else:
    sens.append(["SA7 quarterly","run 01b+02b first","",""])
pd.DataFrame(sens,columns=["scenario","BRCA_5y_pct","nonBRCA_5y_pct","diff_pp"]).to_csv(
    os.path.join(SUPP,"tableS2_sensitivity_summary.csv"),index=False)
print("Sensitivity SA1-SA5 + SA7 (Table S2) written.")
print("\nPython analyses complete. Run scripts/04_markov_hierarchical.R (Gray's test, Markov,")
print("hierarchical, SA6) and scripts/05_convergent_validity.py (Findlay + gnomAD).")
