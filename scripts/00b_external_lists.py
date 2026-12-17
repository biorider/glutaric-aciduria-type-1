"""00b_external_lists.py -- GA1 project. Builds reference gene lists from external files (no expression data).
Inputs (GA1_Study/data/external/):
  Schmiesing2018_CellRep_article_and_SI_mmc2.pdf   (article + Supplemental Information; Table S1 on PDF pages 22-25)
  Human.MitoCarta3.0.xls                           (Broad MitoCarta3.0; override path with env MITOCARTA_XLS)
  BrainSpan rows_metadata.csv inside data/genes_matrix_csv.zip and data/gene_array_matrix_csv.zip
Outputs (./out/data/external, ./out/data/processed):
  glutarylome_schmiesing2018_tableS1.csv   all Table S1 rows: mouse gene, brain / liver Kglu site counts
  glutarylome_brain37_human.csv            the 37 brain proteins with human ortholog + BrainSpan presence
  mitocarta3_human_mito_genes.csv, mitocarta3_mitopathways.csv  (CSV exports of sheets A and C)
  mitocarta3_brainspan_map.csv             MitoCarta genes mapped to BrainSpan rows by Entrez, then Ensembl
Run: python 00b_external_lists.py   (pymupdf, pandas, xlrd)
"""
import os, re, zipfile
import pandas as pd, pymupdf
BASE = r"C:\Users\u9urt\Desktop\Makale proje\GA1_Study\data"
EXT = os.path.join(BASE, "external")
MC_XLS = os.environ.get("MITOCARTA_XLS", os.path.join(EXT, "Human.MitoCarta3.0.xls"))
OUT = "out"; os.makedirs(f"{OUT}/data/external", exist_ok=True); os.makedirs(f"{OUT}/data/processed", exist_ok=True)

# ---- Table S1: parse by word x-position (Gene column x~358, Brain x~435-476, Liver x~476-530)
doc = pymupdf.open(os.path.join(EXT, "Schmiesing2018_CellRep_article_and_SI_mmc2.pdf"))
rows = []
for pi in range(21, 25):
    W = doc[pi].get_text("words")
    for g in [w for w in W if 330 < w[0] < 420 and re.match(r"^[A-Z][A-Za-z0-9]+$", w[4]) and w[4] != "Gene"]:
        y = (g[1] + g[3]) / 2
        same = [w for w in W if abs((w[1] + w[3]) / 2 - y) < 4]
        b = [w[4] for w in same if 435 < w[0] < 476 and re.match(r"^\d+", w[4])]
        l = [w[4] for w in same if 476 <= w[0] < 530 and re.match(r"^\d+", w[4])]
        rows.append(dict(pdf_page=pi + 1, mouse_gene=g[4], brain_kglu_sites=int(b[0]) if b else None,
                         liver_kglu_sites=int(l[0]) if l else None))
s1 = pd.DataFrame(rows)
s1.to_csv(f"{OUT}/data/external/glutarylome_schmiesing2018_tableS1.csv", index=False)
brain = s1[s1.brain_kglu_sites.notna()].copy()
assert len(brain) == 37 and brain.brain_kglu_sites.sum() == 73, "Table S1 parse does not reproduce 37 proteins / 73 sites"

# ---- MitoCarta3.0
mc = pd.read_excel(MC_XLS, sheet_name="A Human MitoCarta3.0")
allg = pd.read_excel(MC_XLS, sheet_name="B Human All Genes")
pd.read_excel(MC_XLS, sheet_name="C MitoPathways").to_csv(f"{OUT}/data/external/mitocarta3_mitopathways.csv", index=False)
mc.to_csv(f"{OUT}/data/external/mitocarta3_human_mito_genes.csv", index=False)

# ---- Mouse -> human: uppercase symbol in MitoCarta 'All Genes'; three manual mappings via MitoCarta synonyms/description
MANUAL = {"Atp5b": "ATP5F1B", "Atp5o": "ATP5PO", "D10Jhu81e": "GATD3A"}  # GATD3A synonyms include C21orf33|ES1
sym = set(allg.Symbol.astype(str))
brain["human_symbol"] = [MANUAL.get(g, g.upper()) for g in brain.mouse_gene]
brain["mapping"] = ["manual (MitoCarta synonym)" if g in MANUAL else "uppercase symbol" for g in brain.mouse_gene]
assert brain.human_symbol.isin(sym).all()
brain["brain_only"] = brain.liver_kglu_sites.isna()

# ---- Map to BrainSpan rows by Entrez, then Ensembl
def rows_meta(z):
    with zipfile.ZipFile(os.path.join(BASE, z)) as zf: return pd.read_csv(zf.open("rows_metadata.csv"))
maps = {}
for nm, z in [("rnaseq", "genes_matrix_csv.zip"), ("array", "gene_array_matrix_csv.zip")]:
    r = rows_meta(z)
    ent = dict(zip(pd.to_numeric(r.entrez_id, errors="coerce").astype("Int64").astype(str), r.ensembl_gene_id))
    ens = set(r.ensembl_gene_id.astype(str)); sym2ens = dict(zip(r.ensembl_gene_id, r.gene_symbol))
    def m(row):
        hid = str(row.HumanGeneID)
        if hid in ent: return ent[hid], "entrez"
        for x in [hid] + str(row.EnsemblGeneID_mapping_version_20200130).split("|"):
            if x in ens: return x, "ensembl"
        return None, None
    res = mc.apply(lambda row: pd.Series(m(row)), axis=1)
    mc[f"brainspan_{nm}_ensembl"] = res[0]; mc[f"brainspan_{nm}_via"] = res[1]
    mc[f"brainspan_{nm}_symbol"] = res[0].map(sym2ens)
keep = ["HumanGeneID", "MouseOrthologGeneID", "Symbol", "MitoCarta3.0_MitoPathways",
        "brainspan_rnaseq_ensembl", "brainspan_rnaseq_symbol", "brainspan_rnaseq_via",
        "brainspan_array_ensembl", "brainspan_array_symbol", "brainspan_array_via"]
mc[keep].to_csv(f"{OUT}/data/processed/mitocarta3_brainspan_map.csv", index=False)
brain = brain.merge(mc[keep], left_on="human_symbol", right_on="Symbol", how="left").drop(columns="Symbol")
brain.to_csv(f"{OUT}/data/processed/glutarylome_brain37_human.csv", index=False)
print("Table S1 rows", len(s1), "| brain", len(brain), "sites", int(brain.brain_kglu_sites.sum()),
      "| brain-only", brain.brain_only.sum(),
      "| MitoCarta->BrainSpan rnaseq", mc.brainspan_rnaseq_ensembl.notna().sum(), "/", len(mc),
      "array", mc.brainspan_array_ensembl.notna().sum(),
      "| brain37 in rnaseq", brain.brainspan_rnaseq_ensembl.notna().sum(), "array", brain.brainspan_array_ensembl.notna().sum())
