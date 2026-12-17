"""08_kegg_maps.py -- KEGG pathway maps (hsa00310, hsa00380, hsa04724) coloured with GA1 study results.
Each human gene box is split: left half = striatum early (0-6 y) vs late (>6 y) log2FC (T1-A genome-wide fit),
right half = striatum vs other regions (T1-B interaction). Box colour = representative gene (highest mean expression among
expressed members of the box); its symbol is printed in the box. Black dot = nominal p < 0.05 for that half.
Mechanism regions are outlined and lettered (explained in the legend). KEGG images/KGML (c) Kanehisa Laboratories;
journal use requires a KEGG copyright permission request (https://www.kegg.jp/feedback/copyright.html).
Inputs: data/external/kegg/{map}.png/.xml (KEGG REST), results/tables/T3_*_genomewide.csv, BrainSpan rows_metadata.csv"""
import os, numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt, xml.etree.ElementTree as ET, requests, zipfile
from matplotlib.patches import Rectangle, FancyBboxPatch
import matplotlib.patheffects as pe
from PIL import Image
OUT = "ga1"; T = f"{OUT}/results/tables"; F = f"{OUT}/results/figures"; K = f"{OUT}/data/external/kegg"
RAW = r"C:\Users\u9urt\Desktop\Makale proje\GA1_Study\data"
os.makedirs(K, exist_ok=True)
for pid in ["hsa00310","hsa00380","hsa04724"]:
    for kind, ext in [("kgml","xml"),("image","png")]:
        p = f"{K}/{pid}.{ext}"
        if not os.path.exists(p): open(p,"wb").write(requests.get(f"https://rest.kegg.jp/get/{pid}/{kind}", timeout=60).content)
with zipfile.ZipFile(os.path.join(RAW, "genes_matrix_csv.zip")) as z: rsm = pd.read_csv(z.open("rows_metadata.csv"))
A3 = pd.read_csv(f"{T}/T3_striatum_age_genomewide.csv"); B3 = pd.read_csv(f"{T}/T3_region_by_age_genomewide.csv")
res = A3[["feature_id","symbol","effect_size","p","mean_log2rpkm"]].rename(columns={"effect_size":"lfcA","p":"pA"}).merge(
      B3[["feature_id","effect_size","p"]].rename(columns={"effect_size":"lfcB","p":"pB"}), on="feature_id", how="inner")
res["entrez"] = res.feature_id.map(dict(zip(rsm.ensembl_gene_id, rsm.entrez_id)))
res = res.dropna(subset=["entrez"]); res["entrez"] = res.entrez.astype(int).astype(str); resE = res.set_index("entrez")

def boxes(pid):
    root = ET.parse(f"{K}/{pid}.xml").getroot(); out = []
    for e in root.findall("entry"):
        if e.get("type") != "gene": continue
        g = e.find("graphics"); ids = [x.split(":")[1] for x in e.get("name").split()]
        hit = resE.loc[[i for i in ids if i in resE.index]]
        rep = hit.sort_values("mean_log2rpkm", ascending=False).iloc[0] if len(hit) else None
        out.append(dict(pathway=pid, kegg_label=g.get("name").split(",")[0], x=int(g.get("x")), y=int(g.get("y")), w=int(g.get("width")), h=int(g.get("height")),
            n_genes=len(ids), n_expressed=len(hit), rep_symbol=rep.symbol if rep is not None else "", lfcA=rep.lfcA if rep is not None else np.nan,
            pA=rep.pA if rep is not None else np.nan, lfcB=rep.lfcB if rep is not None else np.nan, pB=rep.pB if rep is not None else np.nan,
            members_expressed=";".join(map(str, hit.symbol)) if len(hit) else ""))
    return pd.DataFrame(out)

CMAP = mpl.colormaps["RdBu_r"]; NORM = mpl.colors.TwoSlopeNorm(vmin=-0.8, vcenter=0, vmax=0.8)
def draw(pid, regions, tags, name, crop=None, figw=7.1, outline=()):
    img = Image.open(f"{K}/{pid}.png").convert("RGB"); W, H = img.size; bx = boxes(pid)
    x0, y0, x1, y1 = crop if crop else (0, 0, W, H)
    FOOT = 0.85; mh = figw*(y1-y0)/(x1-x0); fig = plt.figure(figsize=(figw, mh + FOOT))
    ax = fig.add_axes([0, FOOT/(mh + FOOT), 1, mh/(mh + FOOT)])
    ax.imshow(img); ax.set_xlim(x0, x1); ax.set_ylim(y1, y0); ax.axis("off")
    for r in bx.itertuples():
        L, Tp = r.x - r.w/2, r.y - r.h/2
        if r.n_expressed == 0:
            ax.add_patch(Rectangle((L, Tp), r.w, r.h, fc="0.88", ec="0.5", lw=.5, hatch="////", zorder=2)); continue
        for k, (v, p) in enumerate([(r.lfcA, r.pA), (r.lfcB, r.pB)]):
            ax.add_patch(Rectangle((L + k*r.w/2, Tp), r.w/2, r.h, fc=CMAP(NORM(v)) if pd.notna(v) else "0.88", ec="none", zorder=2))
            if pd.notna(p) and p < 0.05: ax.plot(L + k*r.w/2 + 3.5, Tp + r.h - 3.5, "o", ms=2.2, color="k", zorder=6)
        ax.add_patch(Rectangle((L, Tp), r.w, r.h, fc="none", ec="k", lw=.6, zorder=3))
        ax.text(r.x, r.y + .5, r.rep_symbol, ha="center", va="center", fontsize=3.9, zorder=5, color="k",
                path_effects=[pe.withStroke(linewidth=1.3, foreground="white")])
    for lab, (a, b, c, d) in regions.items():
        ax.add_patch(FancyBboxPatch((a, b), c-a, d-b, boxstyle="round,pad=2,rounding_size=8", fc="none", ec="#6A3D9A", lw=1.3, ls="--", zorder=6))
        ax.text(a + 4, b - 5, lab, fontsize=8, fontweight="bold", color="#6A3D9A", ha="left", va="bottom", zorder=7,
                path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    for sym in outline:
        for r in bx[bx.rep_symbol == sym].itertuples():
            ax.add_patch(Rectangle((r.x - r.w/2 - 2, r.y - r.h/2 - 2), r.w + 4, r.h + 4, fc="none", ec="#B2182B", lw=1.6, zorder=7))
    for txt, (tx, ty) in tags.items():
        ax.text(tx, ty, txt, fontsize=6, color="#B2182B", fontweight="bold", ha="center", va="center", zorder=7, path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    Hf = mh + FOOT
    cax = fig.add_axes([0.06, 0.42/Hf, 0.30, 0.09/Hf])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=NORM, cmap=CMAP), cax=cax, orientation="horizontal"); cb.set_label("log2FC (early vs late)", fontsize=6); cb.ax.tick_params(labelsize=5)
    kx = fig.add_axes([0.42, 0.36/Hf, 0.57, 0.22/Hf]); kx.axis("off"); kx.set_xlim(0, 10); kx.set_ylim(0, 2)
    kx.add_patch(Rectangle((0, .5), .5, 1, fc=CMAP(NORM(-.8)), ec="none")); kx.add_patch(Rectangle((.5, .5), .5, 1, fc=CMAP(NORM(.6)), ec="none")); kx.add_patch(Rectangle((0,.5),1,1,fc="none",ec="k",lw=.6))
    kx.text(1.2, 1.0, "left: striatum early vs late;  right: striatum vs other regions", fontsize=6, va="center")
    kx.plot(0.15, .7, "o", ms=2.2, color="k"); kx.text(7.9, 1.0, "• p < 0.05", fontsize=6, va="center")
    kx.add_patch(Rectangle((9.0, .5), .5, 1, fc="0.88", ec="0.5", hatch="////", lw=.5)); kx.text(9.6, 1.0, "n.e.", fontsize=6, va="center")
    fig.savefig(f"{F}/{name}.pdf"); fig.savefig(f"{F}/{name}.png", dpi=300); plt.close(fig)
    bx.to_csv(f"{T}/{name}_boxes.csv", index=False); return bx

# ---- Regions (pixel boxes from KGML coordinates); letters explained in the figure legend ----
lys = draw("hsa00310",
  regions={"A": (245, 55, 1000, 145), "B": (870, 182, 965, 392), "C": (1000, 358, 1255, 392), "D": (238, 688, 1000, 782)},
  tags={}, outline=("GCDH",), name="Fig7_KEGG_lysine_degradation")
trp = draw("hsa00380",
  regions={"A": (432, 645, 712, 995), "B": (92, 1045, 530, 1090)}, tags={}, outline=("GCDH",), name="FigS1_KEGG_tryptophan_metabolism")
glu = draw("hsa04724",
  regions={"A": (680, 203, 740, 235), "B": (593, 750, 654, 785), "C": (743, 515, 805, 553)}, tags={}, outline=("SLC1A2",), name="FigS2_KEGG_glutamatergic_synapse")
print("done 08")


# ================= Figure 8: redrawn mechanism schematic (hypothesis; no KEGG artwork) =================
t1a = pd.read_csv(f"{T}/T1A_striatum_age_tier1.csv").set_index("symbol"); t1b = pd.read_csv(f"{T}/T1B_region_by_age_tier1.csv").set_index("symbol")
SA = A3.drop_duplicates("symbol").set_index("symbol"); SB = B3.drop_duplicates("symbol").set_index("symbol")
gl = pd.read_csv(r"C:\Users\u9urt\Desktop\Makale proje\GA1_Study\data\processed\glutarylome_brain37_human.csv")
glu_ids = set(gl.brainspan_rnaseq_ensembl.dropna()); gr = res[res.feature_id.isin(glu_ids)]
def val(g):
    if g in t1a.index: return t1a.loc[g,"effect_size"], t1a.loc[g,"p"], t1b.loc[g,"effect_size"], t1b.loc[g,"p"]
    if g == "GLUTARYLOME": return gr.lfcA.mean(), np.nan, gr.lfcB.mean(), np.nan
    a = SA.loc[g] if g in SA.index else None; b = SB.loc[g] if g in SB.index else None
    return (a.effect_size if a is not None else np.nan, a.p if a is not None else np.nan, b.effect_size if b is not None else np.nan, b.p if b is not None else np.nan)
fig, ax = plt.subplots(figsize=(7.1, 4.6)); ax.set_xlim(0, 100); ax.set_ylim(0, 64); ax.axis("off"); fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
def gbox(x, y, g, label=None, w=8.2, h=3.2, red=False):
    a, pa, b, pb = val(g)
    for k, (v, p) in enumerate([(a, pa), (b, pb)]):
        ax.add_patch(Rectangle((x - w/2 + k*w/2, y - h/2), w/2, h, fc=CMAP(NORM(v)) if pd.notna(v) else "0.85", ec="none", hatch=None if pd.notna(v) else "////", zorder=2))
        if pd.notna(p) and p < 0.05: ax.plot(x - w/2 + k*w/2 + 0.6, y - h/2 + 0.6, "o", ms=2.2, color="k", zorder=4)
    ax.add_patch(Rectangle((x - w/2, y - h/2), w, h, fc="none", ec="#B2182B" if red else "k", lw=1.8 if red else .6, zorder=3))
    ax.text(x, y, label or g, ha="center", va="center", fontsize=5.6, style="italic" if (label is None and g.isupper() and g!="GLUTARYLOME") else "normal", zorder=5,
            path_effects=[pe.withStroke(linewidth=1.4, foreground="white")])
def met(x, y, t, ha="center", below=False):
    ax.plot(x, y, "o", ms=3.2, mfc="white", mec="k", mew=.7, zorder=3)
    ax.text(x, y - 1.9 if below else y + 1.9, t, ha=ha, va="top" if below else "bottom", fontsize=5.6, zorder=5)
def arr(x0, y0, x1, y1, ls="-"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=.7, color="0.2", ls=ls, shrinkA=3, shrinkB=3), zorder=1)
# section shading
ax.add_patch(FancyBboxPatch((0.5, 33), 99, 30, boxstyle="round,pad=0,rounding_size=1.5", fc="#F2F2F2", ec="none", zorder=0))
ax.add_patch(FancyBboxPatch((0.5, 1), 99, 29.5, boxstyle="round,pad=0,rounding_size=1.5", fc="#EAF2F8", ec="none", zorder=0))
ax.text(1.5, 61.5, "Glutaryl-CoA production", fontsize=7, fontweight="bold", va="top")
ax.text(1.5, 29, "Clearance and glutamatergic susceptibility", fontsize=7, fontweight="bold", va="top")
Y = 51
met(3.5, Y, "L-Lysine", ha="left"); gbox(12, Y, "AASS"); met(19.5, Y, "AASA"); gbox(26.5, Y, "ALDH7A1"); met(33.5, Y, "2-AAA")
gbox(40.5, Y, "AADAT"); met(47.5, Y, "2-OA"); gbox(55, Y + 3.6, "DHTKD1"); gbox(55, Y, "DLST"); gbox(55, Y - 3.6, "DLD"); met(62.5, Y, "Glutaryl-CoA", below=True)
gbox(70, Y, "GCDH", red=True); ax.text(70, Y + 3.0, "GA1", color="#B2182B", fontsize=6.5, fontweight="bold", ha="center", va="bottom")
met(77, Y, "Crotonyl-CoA", below=True); gbox(85, Y + 3.6, "ECHS1"); gbox(85, Y, "HADH"); gbox(85, Y - 3.6, "ACAT1"); met(94, Y, "Acetyl-CoA")
for x0, x1 in [(3.5, 7.9), (16.1, 19.5), (19.5, 22.4), (30.6, 33.5), (33.5, 36.4), (44.6, 47.5), (47.5, 50.9), (59.1, 62.5), (62.5, 65.9), (74.1, 77), (77, 80.9), (89.1, 94)]: arr(x0, Y, x1, Y)
# tryptophan branch
Yt = 39
met(12, Yt, "L-Tryptophan", below=True); gbox(20, Yt, "KMO"); gbox(29, Yt, "KYNU"); gbox(38, Yt, "HAAO"); gbox(47.5, Yt, "ACMSD")
for x0, x1 in [(12, 15.9), (24.1, 24.9), (33.1, 33.9), (42.1, 43.4)]: arr(x0, Yt, x1, Yt)
arr(47.5, Yt + 1.6, 47.5, Y - 0.6)
# lysine transport
gbox(5, Y - 9, "SLC7A1"); arr(5, Y - 7.4, 3.7, Y - 0.8)
# from glutaryl-CoA down to products / glutarylation
met(58, 24, "GA, 3-OH-GA", below=True); arr(62.5, Y - 4.6, 58.3, 25.0)
gbox(75, 24, "GLUTARYLOME", label="glutarylated proteins (37)", w=17); arr(63.2, Y - 4.6, 72, 25.8); gbox(75, 19.5, "SIRT5")
# clearance
gbox(48, 24, "SLC13A3", label="SLC13A3 (NaDC3)", w=13); arr(57.6, 24, 54.6, 24)
ax.annotate("", xy=(37.6, 24), xytext=(41.3, 24), arrowprops=dict(arrowstyle="-|>", lw=.7, color="0.2"))
ax.text(37.0, 24, "dicarboxylate\ntransport", ha="right", va="center", fontsize=5.4)
gbox(20, 18, "SLC1A2", label="SLC1A2 (GLT-1)", w=13); gbox(20, 13.5, "SLC1A3", label="SLC1A3 (GLAST)", w=13)
gbox(20, 6.5, "GRIN2B/GRIN2A ratio", label="GRIN2B/GRIN2A", w=13); ax.plot(10, 13.5, "o", ms=3.2, mfc="white", mec="k", mew=.7, zorder=3); ax.text(8.6, 13.5, "Glutamate", ha="right", va="center", fontsize=5.6)
arr(10, 13.8, 13.3, 17.6); arr(10, 13.5, 13.3, 13.5); arr(10, 13.2, 13.3, 7.2, ls="--")
# colour key
cax = fig.add_axes([0.62, 0.135, 0.30, 0.022]); cb = fig.colorbar(mpl.cm.ScalarMappable(norm=NORM, cmap=CMAP), cax=cax, orientation="horizontal")
cb.set_label("log2FC (early vs late)", fontsize=6); cb.ax.tick_params(labelsize=5)
kx = fig.add_axes([0.62, 0.205, 0.37, 0.06]); kx.axis("off"); kx.set_xlim(0, 10); kx.set_ylim(0, 2)
kx.add_patch(Rectangle((0, .5), .55, 1, fc=CMAP(NORM(-.7)), ec="none")); kx.add_patch(Rectangle((.55, .5), .55, 1, fc=CMAP(NORM(.5)), ec="none")); kx.add_patch(Rectangle((0,.5),1.1,1,fc="none",ec="k",lw=.6))
kx.plot(.15, .7, "o", ms=2.2, color="k"); kx.text(1.3, 1.0, "left: striatum early vs late\nright: striatum vs other regions;  • p < 0.05", fontsize=5.6, va="center")
fig.savefig(f"{F}/Fig8_mechanism_schematic.pdf"); fig.savefig(f"{F}/Fig8_mechanism_schematic.png", dpi=300); plt.close(fig)
print("done Fig8")
