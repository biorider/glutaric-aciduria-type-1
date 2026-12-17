"""00_metadata_audit.py  --  GA1 striatal developmental expression project, Session 1.
METADATA ONLY. This script never reads expression_matrix.csv, the miRNA count cells, the
E-MTAB-6814 expression tables, or GSE25219 expression rows (preregistration not yet approved).
Inputs : GA1_Study/data/ (raw, read-only).  Outputs: ./out/data/processed/*.csv, ./out/results/tables/*.csv
Run    : python 00_metadata_audit.py   (Python 3.11, pandas, numpy, scipy, xlrd)
"""
import os, re, gzip, zipfile
import numpy as np, pandas as pd, xlrd
from scipy import stats

RAW = r"C:\Users\u9urt\Desktop\Makale proje\GA1_Study\data"
OUT = "out"
os.makedirs(f"{OUT}/data/processed", exist_ok=True); os.makedirs(f"{OUT}/results/tables", exist_ok=True)

def read_zip_csv(z, f):
    with zipfile.ZipFile(os.path.join(RAW, z)) as zf:
        return pd.read_csv(zf.open(f))

def age_years_since_birth(a):
    v, u = a.split(); v = float(v)
    return {"pcw": (v - 40) / 52, "mos": v / 12, "yrs": v}[u]

def window(y):
    if pd.isna(y): return "unknown"
    return "prenatal" if y < 0 else ("0-6y" if y <= 6 else ">6y")

# ---- BrainSpan RNA-seq (Gencode v10, genes) and exon array (genes): column + row metadata only
tabs = {}
for name, z in [("rnaseq", "genes_matrix_csv.zip"), ("array", "gene_array_matrix_csv.zip")]:
    c = read_zip_csv(z, "columns_metadata.csv")
    c["age_years_since_birth"] = c.age.map(age_years_since_birth)
    c["age_years_since_conception"] = c.age_years_since_birth + 40 / 52   # birth = 40 pcw
    c["window"] = c.age_years_since_birth.map(window)
    c["dataset"] = f"BrainSpan_{name}"
    c = c.rename(columns={"donor_name": "donor", "age": "age_raw", "gender": "sex", "structure_acronym": "region"})
    c.to_csv(f"{OUT}/data/processed/sample_table_{name}.csv", index=False)
    tabs[name] = c
    tabs[name + "_rows"] = read_zip_csv(z, "rows_metadata.csv")

# ---- miRNA: header (sample names) and first column (miRNA IDs) only
wb = xlrd.open_workbook(os.path.join(RAW, "MicroRNA.xls"), on_demand=True)
sh = wb.sheet_by_name("miRNA_rawCount")
samples = sh.row_values(0)[1:]
pat = re.compile(r"^(H376_[A-Z]+_\d+)[-_]([A-Za-z0-9]+)(?:-(\w+))?$")
rows = []
for s in samples:
    m = pat.match(s)
    rows.append(dict(sample_name=s, donor=m.group(1).replace("_", "."), region=m.group(2), suffix=m.group(3),
                     name_format="hyphen" if re.match(r"^H376_[A-Z]+_\d+-", s) else "underscore"))
mi = pd.DataFrame(rows)
donor_age = (pd.concat([tabs["rnaseq"], tabs["array"]]).drop_duplicates("donor")
             .set_index("donor")[["age_raw", "age_years_since_birth", "sex"]])
mi = mi.join(donor_age, on="donor")
mi["age_years_since_conception"] = mi.age_years_since_birth + 40 / 52
mi["window"] = mi.age_years_since_birth.map(window)
mi["dataset"] = "BrainSpan_miRNA"
keys_r = set(zip(tabs["rnaseq"].donor, tabs["rnaseq"].region))
keys_a = set(zip(tabs["array"].donor, tabs["array"].region))
mi["has_rnaseq_same_donor_region"] = [(d, r) in keys_r for d, r in zip(mi.donor, mi.region)]
mi["has_array_same_donor_region"] = [(d, r) in keys_a for d, r in zip(mi.donor, mi.region)]
mi.to_csv(f"{OUT}/data/processed/sample_table_mirna.csv", index=False)
mi[["sample_name", "donor", "region", "window", "has_rnaseq_same_donor_region", "has_array_same_donor_region"]] \
  .to_csv(f"{OUT}/data/processed/mirna_mrna_matching.csv", index=False)

# ---- GSE25219 (GPL5175, gene-level) sample annotations: header lines only
hdr = []
with gzip.open(os.path.join(RAW, "GSE25219-GPL5175_series_matrix.txt.gz"), "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"): break
        hdr.append(line.rstrip("\n").split("\t"))
gsm = [v.strip('"') for v in [r for r in hdr if r[0] == "!Sample_geo_accession"][0][1:]]
ch = {r[1].strip('"').split(":")[0]: [v.strip('"').split(": ", 1)[1] for v in r[1:]] for r in hdr if r[0] == "!Sample_characteristics_ch1"}
gse = pd.DataFrame(ch); gse.insert(0, "gsm", gsm)
gse.to_csv(f"{OUT}/data/processed/gse25219_gpl5175_sample_annotation.csv", index=False)

# ---- E-MTAB-6814 experiment design (metadata)
ed = pd.read_csv(os.path.join(RAW, "E-MTAB-6814-experiment-design.tsv"), sep="\t")
oc = "Sample Characteristic[organism part]"
def emtab_years(a):
    v, u = a.split(); v = float(v)
    return {"day": v / 365.25, "month": v / 12, "year": v, "week": (v - 40) / 52}[u]
ed["age_years_since_birth"] = ed["Sample Characteristic[age]"].map(emtab_years)
ed["window"] = ed.age_years_since_birth.map(window)
ed[ed[oc] == "forebrain"].to_csv(f"{OUT}/data/processed/emtab6814_forebrain_design.csv", index=False)

# ---- Sample-count table by dataset x region x window
cnt = []
for name, df in [("BrainSpan_rnaseq", tabs["rnaseq"]), ("BrainSpan_array", tabs["array"]), ("BrainSpan_miRNA", mi)]:
    t = df.groupby(["region", "window"]).size().unstack(fill_value=0)
    t["dataset"] = name; cnt.append(t.reset_index())
t = ed[ed[oc] == "forebrain"].groupby("window").size().to_frame().T; t["region"] = "forebrain"; t["dataset"] = "E-MTAB-6814"
cnt.append(t)
cnt = pd.concat(cnt, ignore_index=True).fillna(0)
cols = ["dataset", "region"] + [c for c in ["prenatal", "0-6y", ">6y", "unknown"] if c in cnt.columns]
cnt[cols].to_csv(f"{OUT}/results/tables/sample_counts_by_window.csv", index=False)

# ---- Study genes present?
GENES = ("AASS AADAT DHTKD1 GCDH ALDH7A1 PIPOX KMO KYNU ACMSD ETFA ETFB ETFDH SLC7A1 SLC7A5 SLC25A21 SLC7A2 "
         "SLC25A29 SLC13A3 SLC22A6 SLC22A8 SLC22A11 SLC13A5 GRIN1 GRIN2A GRIN2B GRIN2C GRIN2D GRIA2 GRIK2 SLC1A2 "
         "SLC1A3 OGDH DLST DLD GLUD1 CA5B SDHA CS OGDHL SIRT5 SLC22A5 CPT1A CRAT GFAP AQP4 AIF1 CD68").split()
gp = pd.DataFrame({"symbol": GENES})
for name in ["rnaseq", "array"]:
    r = tabs[name + "_rows"].drop_duplicates("gene_symbol").set_index("gene_symbol")
    gp[f"{name}_present"] = gp.symbol.isin(r.index)
    gp[f"{name}_ensembl"] = gp.symbol.map(r.ensembl_gene_id)
gp.to_csv(f"{OUT}/data/processed/study_genes_presence.csv", index=False)

# ---- Minimum detectable effect (two-sample t, two-sided, power 0.80) -- design only
def power(d, n1, n2, alpha):
    df = n1 + n2 - 2; tc = stats.t.ppf(1 - alpha / 2, df); nc = d / np.sqrt(1 / n1 + 1 / n2)
    return stats.nct.sf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)
grid = np.arange(0.5, 5, 0.01); mde = []
for n1, n2, lab in [(5, 9, "STR RNA-seq 0-6y vs >6y"), (4, 9, "STR array 0-6y vs >6y"), (6, 6, "STR miRNA 0-6y vs >6y")]:
    for a, al in [(0.05, "0.05"), (0.05 / 7, "0.05/7 (Bonferroni over 7 Tier-1 tests)")]:
        p = np.nan_to_num([power(x, n1, n2, a) for x in grid])
        mde.append(dict(design=lab, n_early=n1, n_late=n2, alpha=al, mde_cohens_d=round(grid[p >= 0.8][0], 2)))
pd.DataFrame(mde).to_csv(f"{OUT}/results/tables/minimum_detectable_effect.csv", index=False)
print("done")
