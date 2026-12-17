"""07_figures.py -- Figures 1-6 for the GA1 study (PDF + 300-dpi PNG). Reads only CSV outputs of scripts 00-06.
Rendering moved from R/ggplot to matplotlib because the R graphics device hung on this Windows host (decision D-018).
Run from the workspace root: python ga1/scripts/07_figures.py   (needs the figure-style helpers: apply_figure_style, panel_letter)"""
import os, numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
OUT = "ga1"; T = f"{OUT}/results/tables"; P = f"{OUT}/data/processed"; F = f"{OUT}/results/figures"
PROJ = r"C:\Users\u9urt\Desktop\Makale proje\GA1_Study"
os.makedirs(F, exist_ok=True)
C = dict(early="#E69F00", late="#0072B2", prenatal="#999999", STR="#D55E00", other="#56B4E9", grey="#7F7F7F", green="#009E73", pink="#CC79A7")
LEV7 = ["AASS","AADAT","DHTKD1","SLC13A3","GRIN2B/GRIN2A ratio","SLC1A2","SLC1A3"]
PRED = {"AASS":"higher","AADAT":"higher","DHTKD1":"higher","SLC13A3":"lower","GRIN2B/GRIN2A ratio":"higher","SLC1A2":"lower","SLC1A3":"lower"}
tr = lambda y: np.log2(np.asarray(y, float) + 40/52)
XB = [-0.5, 0, 1, 4, 10, 40]; XL = ["26 pcw","birth","1 y","4 y","10 y","40 y"]
def save(fig, name):
    fig.savefig(f"{F}/{name}.pdf"); fig.savefig(f"{F}/{name}.png", dpi=300); plt.close(fig)
def gl(s): return "GRIN2B/GRIN2A" if s == "GRIN2B/GRIN2A ratio" else s
def ital(s): return s if s.startswith("GRIN2B/") else f"$\\it{{{s}}}$"

# ---------------- Figure 1: sample map ----------------
reg = ["STR","AMY","HIP","MD","CBC","DFC","VFC","MFC","OFC","M1C","S1C","IPC","A1C","STC","ITC","V1C"]
tabs = [("RNA-seq", pd.read_csv(f"{PROJ}/data/processed/sample_table_rnaseq.csv")),
        ("Exon array", pd.read_csv(f"{PROJ}/data/processed/sample_table_array.csv")),
        ("Small RNA-seq", pd.read_csv(f"{PROJ}/data/processed/sample_table_mirna.csv"))]
fig, axs = plt.subplots(1, 3, figsize=(7.1, 3.4), sharey=True, gridspec_kw=dict(wspace=0.06))
for ax, (nm, d) in zip(axs, tabs):
    d = d[d.region.isin(reg) & d.age_years_since_birth.notna()].copy()
    d["y"] = d.region.map({r: len(reg)-i for i, r in enumerate(reg)})
    ax.axvspan(tr(0), tr(6), color=C["early"], alpha=.12, lw=0); ax.axvline(tr(6), ls="--", lw=.5, color=C["grey"])
    for w, col in [("prenatal", C["prenatal"]), ("0-6y", C["early"]), (">6y", C["late"])]:
        s = d[d.window == w]
        ax.scatter(tr(s.age_years_since_birth[s.region != "STR"]), s.y[s.region != "STR"], s=7, color=col, lw=0, alpha=.85)
        ax.scatter(tr(s.age_years_since_birth[s.region == "STR"]), s.y[s.region == "STR"], s=16, marker="^", color=col, lw=0)
    n = d[d.region=="STR"].window.value_counts()
    ax.set_title(nm, loc="left")
    ax.set_xticks(tr(XB)); ax.set_xticklabels(XL); ax.set_xlim(tr(-0.62), tr(45))
axs[0].set_yticks(range(len(reg), 0, -1)); axs[0].set_yticklabels(reg)
axs[1].set_xlabel("Age (log2 time since conception)")
axs[0].legend(handles=[Line2D([],[],marker="o",ls="",color=C[k],ms=4,label=l) for k,l in [("prenatal","prenatal"),("early","early (0-6 y)"),("late","late (>6 y)")]]
              + [Line2D([],[],marker="^",ls="",color="k",ms=4,label="striatum (STR)")], loc="lower left", bbox_to_anchor=(0,-.36), ncol=4, frameon=False)
fig.subplots_adjust(bottom=.24, top=.86); save(fig, "Fig1_study_design")

# ---------------- Figure 2: striatal trajectories ----------------
tj = pd.read_csv(f"{P}/str_tier1_log2rpkm_all_ages.csv"); t1a = pd.read_csv(f"{T}/T1A_striatum_age_tier1.csv").set_index("symbol")
fig, axs = plt.subplots(2, 4, figsize=(7.1, 5.0)); axs = axs.ravel()
for ax, g in zip(axs, LEV7):
    ax.axvspan(tr(0), tr(6), color=C["early"], alpha=.12, lw=0)
    for w, col in [("prenatal", C["prenatal"]), ("0-6y", C["early"]), (">6y", C["late"])]:
        s = tj[tj.window == w]; ax.scatter(tr(s.age_years_since_birth), s[g], s=9, color=col, lw=0)
    post = tj[tj.window != "prenatal"]
    for w, col in [("0-6y", C["early"]), (">6y", C["late"])]:
        s = post[post.window == w]; x0, x1 = tr(s.age_years_since_birth.min()), tr(s.age_years_since_birth.max())
        ax.hlines(s[g].median(), x0, x1, color=col, lw=1.4)
    r = t1a.loc[g]; star = "  *" if r.fdr < 0.05 else ""
    ax.set_title(f"{ital(gl(g))}{star}", loc="left")
    ax.set_xticks(tr([0, 4, 40])); ax.set_xticklabels(["birth","4 y","40 y"]); ax.margins(y=.08)
axs[0].set_ylabel("log2(RPKM+1)"); axs[4].set_ylabel("log2 GRIN2B - log2 GRIN2A")
ax = axs[7]; ax.axis("off")
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=C[k],ms=4,label=l) for k,l in [("prenatal","prenatal"),("early","early (0-6 y)"),("late","late (>6 y)")]]
          + [Line2D([],[],color="k",lw=1.4,label="group median")], loc="upper left", frameon=False)
fig.tight_layout(h_pad=1.0, w_pad=1.0); save(fig, "Fig2_striatal_trajectories")

# ---------------- Figure 3: Tier-1 forest + per-region ----------------
t1b = pd.read_csv(f"{T}/T1B_region_by_age_tier1.csv").set_index("symbol"); sA = pd.read_csv(f"{T}/T1A_sensitivity_long.csv")
sB = pd.read_csv(f"{T}/T1B_sensitivity_long.csv"); adj = pd.read_csv(f"{T}/tier1_composition_adjusted.csv")
fig = plt.figure(figsize=(7.1, 7.0)); gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.15], hspace=.55, wspace=.12)
yy = {g: len(LEV7)-1-i for i, g in enumerate(LEV7)}
for j, (tab, sens, title, key) in enumerate([(t1a, sA, "Striatum: early vs late", "T1-A"), (t1b, sB, "Striatum vs other regions", "T1-B")]):
    ax = fig.add_subplot(gs[0, 2*j:2*j+2]); ax.axvspan(-.5, .5, color="0.93", lw=0); ax.axvline(0, color="k", lw=.5)
    for g in LEV7:
        y = yy[g]; s = sens[(sens.symbol == g) & ~sens.analysis.str.contains("LOO|primary")]
        oth = s.analysis.str.contains("array|E-MTAB")
        ax.scatter(s.estimate[~oth], np.full((~oth).sum(), y-.25), s=10, facecolor="none", edgecolor=C["grey"], lw=.6)
        ax.scatter(s.estimate[oth], np.full(oth.sum(), y-.25), s=12, marker="x", color=C["grey"], lw=.7)
        a = adj[(adj.symbol == g) & adj.analysis.str.startswith(key) & adj.analysis.str.endswith("ast + neu")]
        ax.scatter(a.estimate, np.full(len(a), y-.25), s=12, marker="^", color=C["green"], lw=0)
        r = tab.loc[g]; sig = r.fdr < 0.05
        ax.hlines(y, r.ci_low, r.ci_high, color="k", lw=.9)
        ax.scatter([r.effect_size], [y], s=26, color=C["STR"] if sig else "white", edgecolor="k", lw=.7, zorder=3)
        ax.text(.99, y+.28, f"FDR {r.fdr:.2g}", transform=ax.get_yaxis_transform(), fontsize=6, va="center", ha="right", color="0.25")
    ax.set_yticks([yy[g] for g in LEV7]); ax.set_yticklabels([ital(gl(g)) for g in LEV7] if j == 0 else [])
    ax.set_title(title, loc="left"); ax.set_xlabel("log2FC (early vs late)"); ax.set_ylim(-.8, 6.6)
    panel_letter(ax, "ab"[j])
fig.axes[0].legend(handles=[Line2D([],[],marker="o",ls="",mfc=C["STR"],mec="k",label="primary, FDR < 0.05"), Line2D([],[],marker="o",ls="",mfc="white",mec="k",label="primary, FDR ≥ 0.05"),
    Line2D([],[],marker="o",ls="",mfc="none",mec=C["grey"],label="model variants (sex, quality, cutoff, comparators)"), Line2D([],[],marker="x",ls="",color=C["grey"],label="exon array / E-MTAB-6814 forebrain"),
    Line2D([],[],marker="^",ls="",color=C["green"],label="+ astrocyte & neuron scores"), Patch(color="0.93",label="|log2FC| < 0.5 (smallest effect of interest)")], loc="upper left", bbox_to_anchor=(0,-.27), ncol=3, frameon=False, fontsize=6)
pr = pd.read_csv(f"{T}/T1B_per_region_age_effects.csv"); genes4 = ["SLC13A3","SLC1A2","AADAT","GRIN2B/GRIN2A ratio"]
order = pr[pr.symbol=="SLC1A2"].sort_values("log2FC_early_minus_late").region.tolist()
for k, g in enumerate(genes4):
    ax = fig.add_subplot(gs[1, k]); d = pr[pr.symbol == g].set_index("region").loc[order]; y = np.arange(len(order))
    cols = [C["STR"] if r == "STR" else C["other"] for r in order]
    ax.axvline(0, color="k", lw=.5); ax.hlines(y, d.ci_low, d.ci_high, colors=cols, lw=.8); ax.scatter(d.log2FC_early_minus_late, y, c=cols, s=10, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(order if k == 0 else []); ax.set_title(ital(gl(g)), loc="left")
    for t in ax.get_yticklabels():
        if t.get_text() == "STR": t.set_color(C["STR"]); t.set_fontweight("bold")
    if k == 0: panel_letter(ax, "c")
fig.text(.5, .035, "log2FC (early vs late) per region", ha="center", fontsize=7)
fig.subplots_adjust(top=.96, bottom=.07, left=.12, right=.93); save(fig, "Fig3_tier1_forest_region")
print("figs 1-3 done")

# ---------------- Figure 4: pathways / glutarylome / modules ----------------
kp = pd.read_csv(f"{T}/T2_kegg_prespecified_fgsea.csv"); sp = pd.read_csv(f"{T}/T3_lysine_pathway_split_posthoc.csv")
glt = pd.read_csv(f"{T}/T2_glutarylome_overlap.csv"); md = pd.read_csv(f"{T}/T2_module_scores.csv")
rows = ([("Prespecified KEGG pathways", r.symbol, r.contrast, r.effect_size, r.p) for r in kp.itertuples()] +
        [("Lysine degradation split (post hoc)", r.feature_id.replace("hsa00310 ","").replace("lysine methyltransferases","histone/protein lysine methyltransferases"), r.contrast, r.effect_size, r.p) for r in sp.itertuples()] +
        [("Glutarylated-protein genes", r.feature_id.replace("Glutarylome ",""), r.contrast, r.effect_size, r.p) for r in glt.itertuples()])
pw = pd.DataFrame(rows, columns=["grp","set","contrast","NES","p"])
groups = list(dict.fromkeys(pw.grp)); cons = ["T1-A STR age","T1-B region x age"]
ctitle = {"T1-A STR age":"Striatum: early vs late", "T1-B region x age":"Striatum vs other regions"}
fig = plt.figure(figsize=(7.1, 6.8)); gs = fig.add_gridspec(2, 2, height_ratios=[1.55, 1], hspace=.42, wspace=.06)
layout = []; y = 0; ticks = []
for g in groups:
    sets = list(dict.fromkeys(pw[pw.grp==g].set)); layout.append((g, y)); y += 0.6
    for s in sets: ticks.append((y+1, s)); y += 1
    y += 1.4
ymap = {s: yy for yy, s in ticks}
for j, cn in enumerate(cons):
    ax = fig.add_subplot(gs[0, j]); d = pw[pw.contrast == cn]
    ax.axvline(0, color="k", lw=.5)
    for r in d.itertuples():
        yy = -ymap[r.set]; col = C["STR"] if r.p < .01 else ("#F0B48A" if r.p < .05 else "white")
        ax.hlines(yy, 0, r.NES, color=C["grey"], lw=.6); ax.scatter(r.NES, yy, s=28, color=col, edgecolor="k", lw=.6, zorder=3)
    if j == 0:
        for g, y0 in layout: ax.text(-0.02, -(y0+0.25), g, transform=ax.get_yaxis_transform(), fontsize=6.5, fontweight="bold", va="center", ha="right")
    ax.set_yticks([-yy for yy, s in ticks]); ax.set_yticklabels([s for yy, s in ticks] if j == 0 else [])
    ax.set_xlim(-2.5, 2.2); ax.set_title(ctitle[cn], loc="left"); ax.set_xlabel("NES")
    if j == 0: fig.text(.01, .965, "a", fontsize=9, fontweight="bold")
fig.axes[1].legend(handles=[Line2D([],[],marker="o",ls="",mfc=c,mec="k",label=l) for c,l in [(C["STR"],"p < 0.01"),("#F0B48A","p < 0.05"),("white","p ≥ 0.05")]],
                   loc="lower right", frameon=False, fontsize=6, title="nominal fgsea p", title_fontsize=6)
mods = list(dict.fromkeys(md.feature_id)); ym = {m: len(mods)-i for i, m in enumerate(mods)}
for j, cn in enumerate(cons):
    ax = fig.add_subplot(gs[1, j]); d = md[md.contrast == cn]
    ax.axvspan(-1.96, 1.96, color="0.93", lw=0); ax.axvline(0, color="k", lw=.5)
    for r in d.itertuples():
        ax.scatter(r.effect_size, ym[r.feature_id], s=22, marker="x" if "Housekeeping" in r.feature_id else "o", color="k")
        ax.text(2.9, ym[r.feature_id], f"n={r.n}", fontsize=5.5, va="center", ha="right", color="0.35")
    ax.set_yticks(list(ym.values())); ax.set_yticklabels(list(ym.keys()) if j == 0 else []); ax.set_xlim(-3.2, 3.0)
    ax.set_xlabel("Module z score"); ax.set_title(ctitle[cn], loc="left")
    if j == 0: fig.text(.01, .37, "b", fontsize=9, fontweight="bold")
fig.subplots_adjust(left=.30, right=.97, top=.95, bottom=.07); save(fig, "Fig4_pathways_glutarylome_modules")

# ---------------- Figure 5: cell-type composition ----------------
sel = pd.read_csv(f"{P}/postnatal_selected_genes_log2rpkm.csv"); ctsc = pd.read_csv(f"{P}/celltype_scores_bretigea.csv")
d = ctsc.merge(sel, on="sample"); ctd = pd.read_csv(f"{T}/celltype_scores_age_difference.csv"); adj = pd.read_csv(f"{T}/tier1_composition_adjusted.csv")
fig = plt.figure(figsize=(7.1, 5.8)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=.5, wspace=.42)
for k, g in enumerate(["SLC1A2","SLC13A3"]):
    ax = fig.add_subplot(gs[0, k])
    for w, col in [("0-6y", C["early"]), (">6y", C["late"])]:
        o = d[(d.region != "STR") & (d.window == w)]; s = d[(d.region == "STR") & (d.window == w)]
        ax.scatter(o.ast, o[g], s=5, color=col, alpha=.35, lw=0); ax.scatter(s.ast, s[g], s=24, marker="^", color=col, edgecolor="k", lw=.4)
    r = np.corrcoef(d.ast, d[g])[0,1]; ax.text(.03, .95, f"r = {r:.2f}", transform=ax.transAxes, fontsize=6, va="top")
    ax.set_title(ital(g), loc="left"); ax.set_xlabel("Astrocyte marker score"); ax.set_ylabel("log2(RPKM+1)" if k == 0 else "")
    if k == 0: panel_letter(ax, "a")
fig.axes[0].legend(handles=[Line2D([],[],marker="o",ls="",color=C["early"],ms=3,label="early (0-6 y)"), Line2D([],[],marker="o",ls="",color=C["late"],ms=3,label="late (>6 y)"),
                   Line2D([],[],marker="^",ls="",mfc="white",mec="k",ms=4,label="striatum")], loc="lower right", frameon=False, fontsize=6)
ax = fig.add_subplot(gs[0, 2]); names = {"ast":"Astrocyte","oli":"Oligodendrocyte","opc":"OPC","mic":"Microglia","end":"Endothelial","neu":"Neuron"}
order = list(names); yy = {c: len(order)-i for i, c in enumerate(order)}
ax.axvline(0, color="k", lw=.5)
for rg, off, col in [("STR", .15, C["STR"]), ("other", -.15, C["other"])]:
    q = ctd[ctd.region == rg].set_index("cell_type")
    for c in order: ax.hlines(yy[c]+off, q.loc[c,"ci_low"], q.loc[c,"ci_high"], color=col, lw=.8); ax.scatter(q.loc[c,"mean_diff_early_minus_late"], yy[c]+off, s=12, color=col, zorder=3)
ax.set_yticks(list(yy.values())); ax.set_yticklabels([names[c] for c in order]); ax.set_xlabel("Δ score (early vs late)")
ax.set_title("Cell-type scores by age", loc="left"); panel_letter(ax, "b")
ax.legend(handles=[Line2D([],[],marker="o",color=C["STR"],ms=3,label="striatum (5 vs 9)"), Line2D([],[],marker="o",color=C["other"],ms=3,label="other regions,\ndonor mean (8 vs 13)")], loc="upper left", bbox_to_anchor=(-.1, -.22), frameon=False, fontsize=5.5, ncol=1)
gl4 = ["SLC13A3","SLC1A2","AADAT","GRIN2B/GRIN2A ratio"]
for j, (key, tab, tt) in enumerate([("T1-A", t1a, "Striatum: early vs late"), ("T1-B", t1b, "Striatum vs other regions")]):
    ax = fig.add_subplot(gs[1, j*1 + (0 if j == 0 else 1)] if False else gs[1, j if j == 0 else slice(1,3)])
    ax.axvline(0, color="k", lw=.5); yv = {g: len(gl4)-i for i, g in enumerate(gl4)}
    for g in gl4:
        ests = [("unadjusted", tab.loc[g,"effect_size"], tab.loc[g,"ci_low"], tab.loc[g,"ci_high"], "k")]
        for lab, pat, col in [("+ astrocyte, neuron", f"{key} + ast + neu", C["green"]), ("+ 5 cell-type scores", f"{key} + ast + neu + oli + mic + end", C["pink"])]:
            a = adj[(adj.symbol == g) & (adj.analysis == pat)]
            if len(a): ests.append((lab, a.estimate.iloc[0], a.ci_low.iloc[0], a.ci_high.iloc[0], col))
        for i, (lab, e, lo, hi, col) in enumerate(ests):
            y = yv[g] + .2 - .2*i; ax.hlines(y, lo, hi, color=col, lw=.9); ax.scatter(e, y, s=14, color=col, zorder=3)
    ax.set_yticks(list(yv.values())); ax.set_yticklabels([ital(gl(g)) for g in gl4] if j == 0 else []); ax.set_title(tt, loc="left"); ax.set_xlabel("log2FC (early vs late)")
    if j == 0: panel_letter(ax, "c")
fig.legend(handles=[Line2D([],[],marker="o",color=c,ms=3,label=l) for c,l in [("k","unadjusted"),(C["green"],"+ astrocyte, neuron scores"),(C["pink"],"+ 5 cell-type scores")]],
                    loc="lower center", ncol=3, frameon=False, fontsize=6)
fig.subplots_adjust(left=.13, right=.98, top=.95, bottom=.13); save(fig, "Fig5_celltype_composition")

# ---------------- Figure 6: miRNA ----------------
mr = pd.read_csv(f"{T}/T2_mirna_age_region.csv"); st = mr[mr.contrast.str.startswith("STR")].copy(); asc = pd.read_csv(f"{T}/T2_mirna_mrna_association.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.6), gridspec_kw=dict(wspace=.32))
ax = axs[0]; o = st[st.tier == "Tier 3"]; c2 = st[st.tier == "Tier 2"]; sig = c2[c2.fdr < .05]
ax.scatter(o.effect_size, -np.log10(o.p), s=5, color="0.8", lw=0, label="other expressed miRNAs")
ax.scatter(c2.effect_size, -np.log10(c2.p), s=10, color=C["other"], lw=0, label="conserved site in a Tier-1 gene")
ax.scatter(sig.effect_size, -np.log10(sig.p), s=16, color=C["STR"], lw=0, label="... and FDR < 0.05")
OFF = {"hsa-miR-34a-5p": (10, 0), "hsa-miR-139-5p": (-30, 14), "hsa-miR-424-5p": (4, 14), "hsa-miR-129-1-3p": (-40, 6), "hsa-miR-19b-3p": (22, -16)}
for r in sig.itertuples():
    dx, dy = OFF.get(r.symbol, (6, 2))
    ax.annotate(r.symbol.replace("hsa-",""), (r.effect_size, -np.log10(r.p)), xytext=(dx, dy), textcoords="offset points",
                fontsize=6, ha="left" if dx > 0 else "right", va="center", arrowprops=dict(arrowstyle="-", lw=.4, color="0.3", shrinkA=0, shrinkB=2))
ax.axvline(0, color="k", lw=.4); ax.set_xlabel("log2FC (early vs late)"); ax.set_ylabel("-log10 p")
ax.set_title("Striatal miRNA age differences", loc="left"); ax.legend(frameon=False, fontsize=5.5, loc="upper left", bbox_to_anchor=(0,-.2), ncol=1); panel_letter(ax, "a"); ax.margins(.08); ax.set_ylim(top=6.3)
ax = axs[1]; gcol = {"AASS":C["early"],"AADAT":C["other"],"DHTKD1":C["green"],"GRIN2A":C["late"],"GRIN2B":C["STR"],"SLC1A2":C["pink"],"SLC1A3":"k"}
for g, col in gcol.items():
    q = asc[asc.gene == g]; ax.scatter(q.beta, -np.log10(q.p), s=10, color=col, lw=0, label=f"{g} ({len(q)})")
crr = pd.read_csv(f"{T}/T2_mirna_candidate_regulators.csv")
for k, r in enumerate(crr.itertuples()):
    ax.annotate(f"{r.mirna.replace('hsa-','')} : {r.gene}", (r.beta, -np.log10(r.p)), xytext=(0.03, 3.3 - 0.3*k), textcoords="data", fontsize=5.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=.4, color="0.3"))

ax.axvline(0, color="k", lw=.4); ax.set_xlabel("Slope (log2 RPKM per SD of miRNA)"); ax.set_ylabel("-log10 p")
ax.set_title("miRNA-target associations", loc="left")
ax.legend(frameon=False, fontsize=5.5, title="target (pairs)", title_fontsize=6, loc="upper left", bbox_to_anchor=(1.0, 1)); panel_letter(ax, "b"); ax.margins(.08)
fig.subplots_adjust(left=.08, right=.84, top=.9, bottom=.34); save(fig, "Fig6_mirna")
print("figs 4-6 done")
