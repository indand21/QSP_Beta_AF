"""
Builds REPORT.md from the computed outputs of 01_audit.py, 02_de_limma.R and 03_meta.R.
All numbers in the tables and in the result statements are read from those CSV files.
"""
import os, sys
import numpy as np, pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
TARGETS = ["NLRP3", "CASP1", "PYCARD", "IL1B", "IL18", "AIM2", "NFKB1", "RELA", "NFKBIA", "TLR2", "TLR4",
           "MYD88", "TNF", "IL6", "CXCL8", "CCL2", "VCAM1", "ICAM1", "MPO", "S100A8", "S100A9", "FCGR3B"]

aud = pd.read_csv("dataset_audit.csv")
smap = pd.read_csv("sample_patient_map.csv", keep_default_na=False)
tt = pd.read_csv("targets_per_dataset.csv")
meta = pd.read_csv("meta_target_genes.csv")
ident = pd.read_csv("identity_pairs.csv", keep_default_na=False)
r1 = pd.read_csv(os.path.join("first_revision", "af_inflammation_DE.csv")).set_index("gene")
r1p = pd.read_csv(os.path.join("first_revision", "poaf_inflammation_DE.csv")).set_index("gene")
summ = pd.read_csv("de_summary.csv").set_index("dataset")
A = aud.set_index("dataset")

# sizes of the R1 BH families (probes in the GPL570 series matrix; rows in the GSE62871 submitter matrix)
import gzip as _gz
with _gz.open(os.path.join("raw", "GSE79768_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="replace") as _f:
    _L = _f.read().split("\n")
_b = [i for i, l in enumerate(_L) if l.startswith("!series_matrix_table_begin")][0]
_e = [i for i, l in enumerate(_L) if l.startswith("!series_matrix_table_end")][0]
n_probes570 = _e - _b - 2                      # minus the ID_REF header line
_n62 = pd.read_csv(os.path.join("raw", "GSE62871_Normalized_data.txt.gz"), sep="\t", index_col=0)
n_rows62 = _n62.shape[0]; max_abs_rowmed62 = float(_n62.median(axis=1).abs().max())

def f(x, d=2):
    return "–" if pd.isna(x) else f"{x:.{d}f}"
def fp(x):
    if pd.isna(x): return "–"
    return f"{x:.2g}" if x >= 0.001 else f"{x:.1e}"
def cell(v):
    return str(v).replace("|", "\\|")
def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(cell(r[c]) for c in cols) + " |")
    return "\n".join(out)

T = {}
# ---------------------------------------------------------------- Table 1: audit
rows = []
for r in aud.itertuples():
    rows.append({
        "Dataset": r.dataset, "Platform": r.platform, "Tissue region(s)": r.tissue_regions,
        "Arrays (case/SR)": f"{r.n_arrays} ({r.n_arrays_case}/{r.n_arrays_SR})",
        "Patients (case/SR)": f"{r.n_patients} ({r.n_patients_case} {r.case_label} / {r.n_patients_SR} SR)",
        "Arrays per patient": r.arrays_per_patient,
        "Linkage (GEO field / rule)": r.linkage,
        "≥ 5 patients per group": r.meets_BJP_n5,
        "Units R1 treated as independent": r.R1_units_treated_as_independent,
        "Role in R2": r.role_in_R2})
T["t1"] = md(pd.DataFrame(rows))

rows = []
for r in aud.itertuples():
    rows.append({"Dataset": r.dataset, "Expression-based identity check (labelled pairs)": r.expression_identity_check,
                 "Sex: GEO field vs expression": r.sex_metadata_discordance,
                 "Patients shared with another series": r.shared_patients_with_other_series,
                 "Duplicated-array check": r.duplicate_array_check,
                 "Notes": r.notes})
T["t1b"] = md(pd.DataFrame(rows))

lines = []
for ds, d in smap.groupby("dataset", sort=False):
    parts = []
    for pid, p in d.groupby("patient_id", sort=False):
        lab = pid.split("_", 1)[1]
        g = "; ".join(f"{x.gsm} {x.region}" for x in p.itertuples())
        st = str(p.identity_status.iloc[0]); flag = ""
        if st.startswith("DISCORDANT"): flag = " **[genotype-discordant pair]**"
        elif st.startswith("not confirmed"): flag = " [pair not confirmed by correlation]"
        if p.also_in_other_series.iloc[0]:
            flag += f" **[same patient as {p.also_in_other_series.iloc[0]}]**"
        src = p.source_patient_label.iloc[0] if ds == "GSE62871" else ""
        parts.append(f"{lab} ({p.group.iloc[0]}{', label ' + src if src else ''}): {g}{flag}")
    lines.append(f"**{ds}** – " + " | ".join(parts))
T["t1c"] = "\n\n".join(lines)

# ---------------------------------------------------------------- Table 2: eligible datasets
prim = tt[tt.analysis == "patient_level_primary"].set_index(["dataset", "gene"])
dupc = tt[tt.analysis == "array_level_duplicateCorrelation"].set_index(["dataset", "gene"])
noov = tt[tt.analysis == "patient_level_excluding_patients_shared_with_GSE79768"].set_index(["dataset", "gene"])
chronic = ["GSE41177", "GSE79768", "GSE115574"]
elig = [d for d in chronic if A.loc[d, "meets_BJP_n5"] == "yes"]
inel = [d for d in chronic if A.loc[d, "meets_BJP_n5"] != "yes"]
rows = []
for g in TARGETS:
    row = {"Gene": g}
    for ds in elig:
        a = prim.loc[(ds, g)]; b = dupc.loc[(ds, g)]
        row[f"{ds} log2FC"] = f(a.log2FC); row[f"{ds} t"] = f(a.t); row[f"{ds} p"] = fp(a.P)
        row[f"{ds} FDR"] = fp(a.FDR_genomewide); row[f"{ds} dupCor p (FDR)"] = f"{fp(b.P)} ({fp(b.FDR_genomewide)})"
        row[f"{ds} R1 log2FC (FDR)"] = f"{f(r1.loc[g, ds + '_log2FC'])} ({fp(float(r1.loc[g, ds + '_FDR']))})"
    rows.append(row)
T["t2_hdr"] = ("Patients: " + "; ".join(f"{ds} {int(prim.loc[(ds,'NLRP3')].n_case)} AF / {int(prim.loc[(ds,'NLRP3')].n_SR)} SR"
                                         for ds in elig) +
               ". log2FC = AF minus SR (patient means). FDR = Benjamini–Hochberg across all genes tested in that dataset (" +
               "; ".join(f"{ds}: {int(summ.loc[ds,'n_genes_tested']):,} genes" for ds in elig) +
               "). dupCor = all arrays, atrial region as fixed effect, limma duplicateCorrelation with patient as block. "
               f"R1 = original array-level OLS, FDR across {n_probes570:,} probes.")
T["t2"] = md(pd.DataFrame(rows))

# ---------------------------------------------------------------- Table 3
rows = []
for g in TARGETS:
    a = prim.loc[("GSE41177", g)]; b = noov.loc[("GSE41177", g)]
    c = prim.loc[("GSE62871", g)] if ("GSE62871", g) in prim.index else None
    has = c is not None and not pd.isna(c.log2FC)
    s2 = tt[(tt.analysis == "secondary_submitter_matrix") & (tt.gene == g)]
    rows.append({"Gene": g,
                 "GSE41177 log2FC, all patients": f(a.log2FC),
                 "GSE41177 log2FC, patients not in GSE79768": f(b.log2FC),
                 "GSE41177 R1 log2FC": f(r1.loc[g, "GSE41177_log2FC"]),
                 "GSE62871 log2FC": f(c.log2FC) if has else "no probe",
                 "GSE62871 t": f(c.t) if has else "–", "GSE62871 p": fp(c.P) if has else "–",
                 "GSE62871 FDR": fp(c.FDR_genomewide) if has else "–",
                 "GSE62871 FDR (submitter matrix)": fp(s2.FDR_genomewide.iloc[0]) if len(s2) and not pd.isna(s2.FDR_genomewide.iloc[0]) else "–",
                 "GSE62871 R1 log2FC (FDR)": (f"{f(r1p.loc[g,'log2FC'])} ({fp(float(r1p.loc[g,'FDR']))})"
                                              if str(r1p.loc[g, 'FDR']) != "no-probe" else "no probe")})
import re as _re
n_sec = int(_re.search(r"\(submitter matrix\): (\d+) genes", summ.loc["GSE62871", "note"]).group(1))
n41 = prim.loc[("GSE41177", "NLRP3")]; n41b = noov.loc[("GSE41177", "NLRP3")]; n62 = prim.loc[("GSE62871", "NLRP3")]
T["t3_hdr"] = (f"GSE41177: {int(n41.n_case)} AF / {int(n41.n_SR)} SR patients ({int(n41b.n_case)} AF / {int(n41b.n_SR)} SR after "
               f"removing the patients also deposited in GSE79768). It is below the n = 5 rule and its group contrast is "
               f"confounded with processing batch, so only point estimates are shown. GSE62871: {int(n62.n_case)} POAF / "
               f"{int(n62.n_SR)} SR patients, one array each; FDR across {int(summ.loc['GSE62871','n_genes_tested']):,} genes "
               f"(primary, feature-extraction files) or across {n_sec:,} genes (secondary, submitter's matrix). "
               f"FCGR3B has no probe on GPL17077.")
T["t3"] = md(pd.DataFrame(rows))

# ---------------------------------------------------------------- Table 4: primary meta
P = meta[meta.analysis == "PRIMARY"].set_index("gene")
rows = []
for g in TARGETS:
    r = P.loc[g]
    rows.append({"Gene": g, "Weighted Z": f(r.stouffer_Z_weighted), "p": fp(r.p_weighted),
                 "BH-FDR (22 genes)": fp(r.BH_weighted_22), "Unweighted Z": f(r.stouffer_Z_unweighted),
                 "BH-FDR unweighted": fp(r.BH_unweighted_22),
                 "Pooled log2FC [95% CI], REML": f"{f(r.RE_log2FC)} [{f(r.RE_CI_low)}, {f(r.RE_CI_high)}]",
                 "I² (%)": f(r.I2, 0), "τ²": f(r.tau2, 3), "Cochran's Q p": fp(r.Q_p),
                 "Same sign": r.sign_concordance,
                 "R1 Z (arrays)": f(r.R1_meta_Z_array_level), "R1 p (unadjusted)": fp(r.R1_meta_p_unadjusted),
                 "R1 p, BH over 22 (recomputed)": fp(r.R1_meta_p_BH22_recomputed)})
T["t4_hdr"] = (f"Datasets: {P.datasets.iloc[0].replace('+', ' + ')}; weights √(independent patients) = √"
               + P.patients.iloc[0].replace("+", " and √") + ". Same sign = number of datasets whose log2FC has the "
               "sign of the pooled estimate. With k = 2, τ² and I² are imprecise.")
T["t4"] = md(pd.DataFrame(rows))

# ---------------------------------------------------------------- Table 5: sensitivity meta
lab = {"SENS_A_plus_GSE41177_without_shared_patients": "A",
       "SENS_B_plus_GSE41177_all_patients": "B",
       "SENS_C_array_level_duplicateCorrelation": "C",
       "SENS_D_excluding_genotype_discordant_pairs": "D"}
rows = []
for g in TARGETS:
    row = {"Gene": g, "Primary BH": fp(P.loc[g, "BH_weighted_22"])}
    for an, L in lab.items():
        r = meta[(meta.analysis == an) & (meta.gene == g)].iloc[0]
        row[f"{L}: Z"] = f(r.stouffer_Z_weighted); row[f"{L}: BH"] = fp(r.BH_weighted_22)
        if L in ("A", "B"):
            row[f"{L}: pooled log2FC [CI]; I²"] = f"{f(r.RE_log2FC)} [{f(r.RE_CI_low)}, {f(r.RE_CI_high)}]; {f(r.I2,0)}%"
    rows.append(row)
descs = meta.drop_duplicates("analysis").set_index("analysis").analysis_description
T["t5_hdr"] = "\n".join(f"- **{L}**: {descs[an]} (patients " + meta[meta.analysis == an].patients.iloc[0].replace('+', ' + ')
                        + ")" for an, L in lab.items())
T["t5"] = md(pd.DataFrame(rows))

d = summ.reset_index()[["dataset", "n_genes_tested", "n_arrays", "n_patients", "n_case", "n_SR",
                        "dupcor_consensus_rho", "n_FDR05_patient", "n_FDR05_dupcor", "note"]].copy()
d["n_FDR05_dupcor"] = d.n_FDR05_dupcor.map(lambda x: "–" if pd.isna(x) else f"{int(x)}")
d["dupcor_consensus_rho"] = d.dupcor_consensus_rho.map(lambda x: "–" if pd.isna(x) else f"{x:.2f}")
d["note"] = d.note.fillna("")
d.columns = ["Dataset", "Genes tested", "Arrays", "Patients", "Case", "SR", "Within-patient correlation (dupCor)",
             "Genes FDR < 0.05 (patient-level)", "Genes FDR < 0.05 (dupCor)", "Note"]
T["t6"] = md(d)

# ---------------------------------------------------------------- computed statements
tot_arrays = int(A.loc[chronic, "n_arrays"].sum())
tot_labels = int(A.loc[chronic, "n_patients"].sum())
shared = smap[(smap.dataset == "GSE41177") & (smap.also_in_other_series != "")].patient_id.unique()
n_shared = len(shared)
uniq = tot_labels - n_shared
small = {ds: f"{A.loc[ds,'case_label']} {A.loc[ds,'n_patients_case']} / SR {A.loc[ds,'n_patients_SR']}" for ds in inel}
sig = {an: meta[(meta.analysis == an) & (meta.BH_weighted_22 < 0.05)].gene.tolist() for an in meta.analysis.unique()}
sigu = meta[(meta.analysis == "PRIMARY") & (meta.BH_unweighted_22 < 0.05)].gene.tolist()
nom = P[P.p_weighted < 0.05]
re_ex0 = P[(P.RE_CI_low > 0) | (P.RE_CI_high < 0)]
minBH = P.BH_weighted_22.min(); minBH_g = P.BH_weighted_22.idxmin()
g62 = prim.loc["GSE62871"]; g62 = g62[~g62.log2FC.isna()]
s62 = tt[(tt.analysis == "secondary_submitter_matrix") & ~tt.log2FC.isna()]
disc_pairs = ident[ident.identity_status.str.startswith("DISCORDANT")]
notconf = ident[ident.identity_status.str.startswith("not confirmed")]
sexdisc = smap[smap.sex_meta_vs_expression == "DISCORDANT"].patient_id.unique().tolist()
gl = ", ".join

n_single = int((smap[smap.dataset.isin(chronic)].groupby("patient_id").size() == 1).sum())
single_ds = sorted(smap[smap.dataset.isin(chronic) & (smap.n_arrays_patient == 1)].dataset.unique())
ov = pd.read_csv("cross_dataset_overlap.csv", keep_default_na=False)
ov_yes = ov[ov.same_patient_call.str.startswith("YES")]
n_code_match = int(ov_yes.same_patient_call.str.contains("lab code").sum())
headline = ["S100A8", "S100A9", "FCGR3B", "CASP1", "PYCARD"]
het = [g for g in headline if P.loc[g, "Q_p"] < 0.05]
def ab_ci_statement():
    out = []
    for an, L in [("SENS_A_plus_GSE41177_without_shared_patients", "A"), ("SENS_B_plus_GSE41177_all_patients", "B")]:
        m = meta[(meta.analysis == an) & (meta.gene.isin(sig.get(an, [])))]
        inc = m[(m.RE_CI_low <= 0) & (m.RE_CI_high >= 0)].gene.tolist()
        exc = m[~m.gene.isin(inc)].gene.tolist()
        out.append(f"in {L}, the random-effects 95% CI includes zero for {gl(inc) or 'none'}" +
                   (f" and excludes zero for {gl(exc)}" if exc else "") +
                   f" (I² {f(m.I2.min(),0)}–{f(m.I2.max(),0)}%)" if len(m) else f"{L}: no significant genes")
    return "; ".join(out)
nlrp3_dir = "negative" if P.loc["NLRP3", "stouffer_Z_weighted"] < 0 else "positive"
r1_nlrp3_dir = "positive" if P.loc["NLRP3", "R1_meta_Z_array_level"] > 0 else "negative"
r1_sig_cyto = [x for x in ["IL1B", "IL6", "TNF", "NFKB1", "RELA", "NFKBIA", "VCAM1", "ICAM1"]
               if P.loc[x, "R1_meta_p_unadjusted"] < 0.05]
no_ident = all(str(x).startswith("0 identical") for x in aud.duplicate_array_check)

def dsvals(g, ds):
    a = prim.loc[(ds, g)]
    return f"{ds} log2FC {f(a.log2FC)}, p {fp(a.P)}"

claims = []
c1 = ["S100A8", "S100A9", "FCGR3B", "CASP1", "PYCARD"]
for g in c1:
    r = P.loc[g]
    sens = [L for an, L in lab.items() if g in sig.get(an, [])]
    nom_ds = [ds for ds in elig if prim.loc[(ds, g)].P < 0.05]
    if r.BH_weighted_22 < 0.05:
        verdict = "Survives"
    else:
        verdict = (f"Does not survive (BH-FDR {fp(r.BH_weighted_22)})" +
                   ("; positive in all eligible datasets" if r.sign_concordance.startswith(str(len(elig))) else "") +
                   (f"; nominal effect only in {gl(nom_ds)}" if 0 < len(nom_ds) < len(elig)
                    else "; no nominal effect in any eligible dataset" if not nom_ds else ""))
    claims.append({"R1 claim": "Consistently up in AF; significant in meta-analysis", "Gene": g,
                   "R1 meta (arrays)": f"Z {f(r.R1_meta_Z_array_level)}, p {fp(r.R1_meta_p_unadjusted)}",
                   "R2 primary (patients)": (f"Z {f(r.stouffer_Z_weighted)}, p {fp(r.p_weighted)}, BH {fp(r.BH_weighted_22)}; "
                                            f"pooled {f(r.RE_log2FC)} [{f(r.RE_CI_low)}, {f(r.RE_CI_high)}], I² {f(r.I2,0)}%, "
                                            f"sign {r.sign_concordance}"),
                   "Per dataset": "; ".join(dsvals(g, ds) for ds in elig),
                   "BH < 0.05 in sensitivity analyses": ", ".join(sens) if sens else "none",
                   "Verdict": verdict})
g = "NLRP3"; r = P.loc[g]
claims.append({"R1 claim": "NLRP3 not robust", "Gene": g,
               "R1 meta (arrays)": f"Z {f(r.R1_meta_Z_array_level)}, p {fp(r.R1_meta_p_unadjusted)}",
               "R2 primary (patients)": f"Z {f(r.stouffer_Z_weighted)}, p {fp(r.p_weighted)}, BH {fp(r.BH_weighted_22)}; "
                                        f"pooled {f(r.RE_log2FC)} [{f(r.RE_CI_low)}, {f(r.RE_CI_high)}]",
               "Per dataset": "; ".join(dsvals(g, ds) for ds in elig),
               "BH < 0.05 in sensitivity analyses": ", ".join(L for an, L in lab.items() if g in sig.get(an, [])) or "none",
               "Verdict": "Survives (no association); the R1 positive direction came from GSE41177"
                          if r.BH_weighted_22 >= 0.05 else "Does not survive"})
grp = ["IL1B", "IL6", "TNF", "NFKB1", "RELA", "NFKBIA", "VCAM1", "ICAM1"]
sub = P.loc[grp]
anysig = sub[sub.BH_weighted_22 < 0.05].index.tolist()
nomg = sub[sub.p_weighted < 0.05].index.tolist()
ciex = sub[(sub.RE_CI_low > 0) | (sub.RE_CI_high < 0)].index.tolist()
claims.append({"R1 claim": "IL1B/IL6/TNF/NF-κB/adhesion: no consistent change", "Gene": gl(grp),
               "R1 meta (arrays)": "; ".join(f"{x} p {fp(P.loc[x,'R1_meta_p_unadjusted'])}" for x in r1_sig_cyto) +
                                   " (significant in R1's own table, contrary to its text)",
               "R2 primary (patients)": f"BH range {fp(sub.BH_weighted_22.min())}–{fp(sub.BH_weighted_22.max())}; "
                                        f"nominal p < 0.05: {gl(nomg) or 'none'}; pooled CI excluding 0: {gl(ciex) or 'none'}",
               "Per dataset": "see Table 2",
               "BH < 0.05 in sensitivity analyses": "; ".join(f"{L}: {gl([x for x in grp if x in sig.get(an, [])])}"
                                                              for an, L in lab.items() if any(x in sig.get(an, []) for x in grp)) or "none",
               "Verdict": ("Survives: no gene reaches BH-FDR < 0.05" if not anysig else "Partly: " + gl(anysig) + " significant")})
claims.append({"R1 claim": "GSE62871: nothing significant, all FDR > 0.78", "Gene": "21 genes with a probe",
               "R1 meta (arrays)": "–",
               "R2 primary (patients)": (f"genome-wide FDR < 0.05: {int(summ.loc['GSE62871','n_FDR05_patient'])} of "
                                         f"{int(summ.loc['GSE62871','n_genes_tested']):,} genes; target FDR "
                                         f"{fp(g62.FDR_genomewide.min())}–{fp(g62.FDR_genomewide.max())}; smallest target p "
                                         f"{fp(g62.P.min())} ({g62.P.idxmin()})"),
               "Per dataset": f"submitter-matrix check: target FDR {fp(s62.FDR_genomewide.min())}–{fp(s62.FDR_genomewide.max())}",
               "BH < 0.05 in sensitivity analyses": "not meta-analysed",
               "Verdict": "Survives" if g62.FDR_genomewide.min() >= 0.05 else "Does not survive"})
T["claims"] = md(pd.DataFrame(claims))

# ---------------------------------------------------------------- REPORT.md
g41s = smap[smap.dataset == "GSE41177"]
def _d(x): x = str(x); return f"{x[:4]}-{x[4:6]}-{x[6:8]}"
_sr = g41s[g41s.group == "SR"].scan_date_from_raw_file.astype(str); _af = g41s[g41s.group == "AF"].scan_date_from_raw_file.astype(str)
batch41 = (f"the CEL file names show that all SR arrays were scanned {_d(_sr.min())} to {_d(_sr.max())} and all AF arrays "
           f"{_d(_af.min())} to {_d(_af.max())}, so AF vs SR is completely confounded with processing batch")
hl_gsm79 = [g for g in headline if prim.loc[("GSE79768", g)].P < 0.05 and prim.loc[("GSE115574", g)].P >= 0.05]
hl_none = [g for g in headline if all(prim.loc[(ds, g)].P >= 0.05 for ds in elig)]
def re_excl(an):
    m = meta[(meta.analysis == an)]
    m = m[(m.RE_CI_low > 0) | (m.RE_CI_high < 0)]
    return gl(f"{r.gene} {f(r.RE_log2FC)} [{f(r.RE_CI_low)}, {f(r.RE_CI_high)}], Stouffer BH {fp(r.BH_weighted_22)}"
              for r in m.itertuples()) or "none"
rep = f"""# R2 patient-level audit and reanalysis of the GEO atrial transcriptomes (reviewer comment 4)

Generated by `04_build_report.py` from the outputs of `01_audit.py`, `02_de_limma.R` and `03_meta.R`.
Every number below is read from those outputs; the scripts reproduce everything from the public GEO files (`00_download.py`).

## Summary

- The three chronic-AF series contain **{tot_arrays} arrays from {tot_labels} patient labels**, not {tot_arrays} independent
  patients. Every chronic-AF patient contributed two atrial regions except {n_single} single-array patients
  (in {gl(single_ds)}).
- **{n_shared} patients appear in both GSE41177 and GSE79768** (same institution). Expression identity, identical sex and age,
  and for {n_code_match} of them the same laboratory code in the CEL file names show this. The three series therefore contain
  {uniq} distinct individuals. R1 counted these patients twice in its meta-analysis.
- **GSE41177 has only {A.loc['GSE41177','n_patients_SR']} sinus-rhythm patients** (below n = 5). In addition,
  {batch41}. It is reported descriptively and enters only labelled sensitivity analyses. The primary meta-analysis
  uses {' and '.join(elig)}.
- **Primary result: no target gene reaches BH-FDR < 0.05** in the patient-level meta-analysis (smallest BH-FDR
  {fp(minBH)}, {minBH_g}). Nominal p < 0.05: {gl(f"{x} (p {fp(P.loc[x,'p_weighted'])})" for x in nom.index) or 'none'}.
  The R1 headline genes (S100A8, S100A9, FCGR3B, CASP1, PYCARD) are positive in both eligible series.
  - A nominal effect is present only in GSE79768 for {gl(hl_gsm79) or 'none'}.
  - No nominal effect in either series for {gl(hl_none) or 'none'}.
  - Significant between-series heterogeneity (Q p < 0.05): {gl(het) or 'none'}.
- GSE62871 (POAF): {int(summ.loc['GSE62871','n_FDR05_patient'])} of {int(summ.loc['GSE62871','n_genes_tested']):,} genes have
  FDR < 0.05; the target-gene FDRs range from {fp(g62.FDR_genomewide.min())} to {fp(g62.FDR_genomewide.max())}.

## (a) Audit

### Table 1. Dataset-level audit

{T['t1']}

### Table 1b. Linkage verification and other audit findings

{T['t1b']}

**How linkage was established.** In all four series, the patient linkage is **documented in GEO metadata**; none of it
had to be inferred from the data:

- **GSE41177:** `!Sample_title` index within group, for example `AF_LAA_9` and `AF_LAPV_9`. Gender, age and AF
  duration are identical within every pair, and most CEL file names carry the same laboratory patient code.
- **GSE79768:** `!Sample_title` index, which equals the CEL file stem (`14L`/`14R`).
- **GSE115574:** `!Sample_title` and CEL stem `<AF|SR><kk><L|R>`.
- **GSE62871:** one array per GSM, with the label taken from `!Sample_characteristics_ch1 "individual_time of day"`.

Every array could be assigned to a patient. The labels were then checked against the expression data. Three
features were used:

- sex-chromosome genes (XIST minus RPS4Y1, DDX3Y, KDM5D and EIF1AY);
- autosomal genotype-dependent transcripts (GSTT1, HLA-DQA1, HLA-DRB4, ERAP2, CHURC1, PSPH and others). These were
  chosen as probes whose within-patient pair correlation exceeds 0.8 in the *other* GPL570 series, so the series being
  checked never selected its own probes;
- on/off calls for common null-expression polymorphisms (GSTT1, GSTM1, ERAP2, HLA-DRB4 and HLA-DQA1).

**Pairs whose labels the expression data contradict:** {gl(disc_pairs.patient_id.tolist())}. Their arrays disagree at
on/off genotype markers ({'; '.join(f"{r.patient_id}: {r.onoff_markers_discordant}" for r in disc_pairs.itertuples())}),
so each pair probably does not come from a single individual.

**Pairs not confirmed by correlation but with concordant markers:** {gl(notconf.patient_id.tolist()) or 'none'}.

**Sex in GEO contradicted by expression:** {gl(sexdisc) or 'none'}.

These patients keep their GEO labels in the primary analysis. Sensitivity analysis D removes the discordant pairs.

### Table 1c. Patient identifiers linking repeated arrays (patient: GSM accession and region)

{T['t1c']}

The full GSM → patient → group → region map, with the metadata field used for each array, is in
`sample_patient_map.csv`.

## (b) Methods (for the Supplement)

*Patient-level reanalysis of public atrial transcriptomes.* Three chronic atrial fibrillation (AF) series (GSE41177,
GSE79768, GSE115574; Affymetrix HG-U133 Plus 2.0) and one post-operative AF (POAF) series (GSE62871; pre-operative
right atrial appendage; Agilent SurePrint G3 Human GE v2) were audited at the level of the patient. Arrays were assigned
to patients from the GEO sample titles (for GSE62871, from the sample characteristic identifying the individual). This
assignment was cross-checked against the demographic fields and raw-file names and verified in the expression data with
sex-chromosome genes and genotype-dependent autosomal transcripts selected in independent series; the same check
identified patients deposited in more than one series. Affymetrix series-matrix values (log2) were quantile normalised
across all arrays of a series. Agilent feature-extraction intensities were background-corrected (normexp, offset 16),
log2-transformed and quantile normalised, and replicate probes were averaged. Probe-to-gene collapse was performed
before any testing: each gene was represented by the single probe with the highest mean normalised expression across
all arrays of the series, chosen without reference to group, and control probes and probes annotated to more than one
gene were discarded. In the primary analysis the arrays from each patient (different atrial regions) were averaged, so
that the patient was the experimental unit. AF (or POAF) was then compared with sinus rhythm using limma linear models
with empirical Bayes moderation (Ritchie et al., 2015), and P values were adjusted by the Benjamini–Hochberg (BH)
method across all genes tested in that series. In a sensitivity analysis, all arrays were analysed with atrial region
as a fixed effect and the within-patient correlation estimated by duplicateCorrelation, with patient as the block
(Smyth et al., 2005). In line with the journal's requirement for at least five independent experimental units per
group, a series with fewer than five patients in either group ({gl(f"{k}: {v}" for k, v in small.items())}) was excluded
from inferential statistics and is reported descriptively; it enters only clearly labelled sensitivity
meta-analyses, after removal of patients duplicated in another series. For the 22 pre-specified target genes, results
from the eligible series were combined by a signed Stouffer method, z_i = sign(log2FC_i)·Φ⁻¹(1 − p_i/2) and
Z = Σw_i·z_i/√(Σw_i²), with two-sided P values. The weights were w_i = √n_i, where n_i is the number of independent
patients: √n weighting is the recommended choice for the weighted Z test, because the expected z statistic increases
with √n under a common effect (Whitlock, 2005; Zaykin, 2011), and patients rather than arrays are the independent
units. The unweighted Stouffer Z is also reported. Meta-analysis P values were adjusted by the BH method across the 22
target genes, which constitute the correction family. Between-series consistency was assessed by random-effects
meta-analysis of log2 fold changes (restricted maximum likelihood, metafor; standard error = log2FC/moderated t;
Viechtbauer, 2010), summarised by Cochran's Q, I², τ² and sign concordance. GSE62871 was analysed separately and was
not pooled with the chronic-AF series. Analyses used R 4.5.1 with limma 3.66.0 and metafor 4.8.0.

## (c) Results for the 22 target genes

### Table 2. Eligible chronic-AF series (patient-level limma, AF vs SR)

{T['t2_hdr']}

{T['t2']}

### Table 3. GSE41177 (descriptive only) and GSE62871 (POAF vs SR)

{T['t3_hdr']}

{T['t3']}

### Table 4. Primary meta-analysis

{T['t4_hdr']}

{T['t4']}

### Table 5. Sensitivity meta-analyses (weighted Stouffer Z, BH over 22 genes)

{T['t5_hdr']}

Genes with BH-FDR < 0.05:

- Primary: {gl(sig['PRIMARY']) or 'none'}
- A: {gl(sig['SENS_A_plus_GSE41177_without_shared_patients']) or 'none'}
- B: {gl(sig['SENS_B_plus_GSE41177_all_patients']) or 'none'}
- C: {gl(sig['SENS_C_array_level_duplicateCorrelation']) or 'none'}
- D: {gl(sig['SENS_D_excluding_genotype_discordant_pairs']) or 'none'}
- Unweighted Stouffer, primary: {gl(sigu) or 'none'}

The A and B signals come from GSE41177: {ab_ci_statement()}.

Random-effects pooled log2FC whose 95% CI excludes zero:

- Primary: {re_excl('PRIMARY')}
- A: {re_excl('SENS_A_plus_GSE41177_without_shared_patients')}
- B: {re_excl('SENS_B_plus_GSE41177_all_patients')}

{T['t5']}

### Table 6. Genome-wide summary per series

{T['t6']}

## (d) Which R1 claims survive

{T['claims']}

**Plain statement.**

- **R1 claim that does not survive:** that S100A8, S100A9, FCGR3B, CASP1 and PYCARD are consistently up-regulated in AF
  and significant in meta-analysis. With patients as the unit and only series meeting the n ≥ 5 rule, none of these
  genes reaches BH-FDR < 0.05. Their direction is positive in both eligible series, but any nominal effect is confined
  to GSE79768 ({gl(f"{x} p {fp(prim.loc[('GSE79768',x)].P)}" for x in hl_gsm79)}). In GSE115574 the log2FC for the
  same genes is small ({gl(f"{x} {f(prim.loc[('GSE115574',x)].log2FC)}" for x in hl_gsm79)}), and PYCARD shows no
  nominal effect in either series.
  - The large R1 effects came from GSE41177 (log2FC
    {gl(f"{x} {f(prim.loc[('GSE41177',x)].log2FC)}" for x in ['S100A8','S100A9','FCGR3B'])}). That series has
    {A.loc['GSE41177','n_patients_SR']} SR patients whose arrays were processed in a different batch from all AF arrays.
  - Statistical significance reappears only when this ineligible series is added (sensitivity analyses A and B).
    Even then, {ab_ci_statement()}.
- **R1 claims that survive:**
  - NLRP3 is not robust. Its primary-analysis direction is {nlrp3_dir}; in R1 it was {r1_nlrp3_dir}.
  - IL1B, IL6, TNF, the NF-κB genes and the adhesion molecules show no consistent change, since none reaches
    BH-FDR < 0.05. Exception to note: the pooled random-effects estimate for {gl(ciex) or 'none'} excludes zero
    (lower in AF) even though its Stouffer BH-FDR is {gl(fp(P.loc[x,'BH_weighted_22']) for x in ciex) or '–'}.
  - R1's own Table S5 listed {gl(r1_sig_cyto)} with meta p < 0.05 (all lower in AF), so the R1 text and table
    disagreed.
  - Nothing is significant in GSE62871.
- **Wording for the manuscript.** The chronic-AF transcriptomes support at most a non-significant trend towards higher
  neutrophil-marker expression (S100A8, S100A9, FCGR3B) in AF. They should not be cited as independent validation of
  inflammasome or neutrophil up-regulation.

## (e) Other discrepancies found in R1

1. **Unit of analysis.** R1 treated {tot_arrays} arrays as independent patients. They come from {tot_labels} patient
   labels and {uniq} distinct individuals. The within-patient correlation estimated by duplicateCorrelation was
   {gl(f"{ds} {summ.loc[ds,'dupcor_consensus_rho']:.2f}" for ds in chronic)}. An atrial-region covariate does not
   remove this correlation.
2. **Patients duplicated across series.** {gl(f"{a}={b}" for a, b in smap[(smap.dataset=='GSE41177') & (smap.also_in_other_series!='')][['patient_id','also_in_other_series']].drop_duplicates().itertuples(index=False))}.
   R1 combined GSE41177 and GSE79768 as independent studies. The processed arrays are not identical copies (Table 1b),
   so these are the same patients, not re-posted files.
3. **GSE41177 group/batch confounding and small SR group:** {batch41}. With only
   {A.loc['GSE41177','n_patients_SR']} SR patients, {int(summ.loc['GSE41177','n_FDR05_patient']):,} genes reach FDR < 0.05,
   which is consistent with batch effects. R1's Table S5 caption itself notes a global +0.92 log2 shift in GSE41177,
   which quantile normalisation removes only at the global level.
4. **BH family and collapse order.** R1 applied BH across all {n_probes570:,} probes ({n_rows62:,} rows for GSE62871) and collapsed
   probes to genes after testing. Its docstring says "BH FDR across all genes". The meta-analysis p values in R1 Table S5
   were unadjusted, and the Stouffer weights were √(arrays).
5. **GSE62871 processing in R1.** The submitter's matrix is median-centred per probe (largest absolute row median
   {max_abs_rowmed62:.1e}). The R1
   collapse "by maximum mean expression" therefore had no absolute-intensity basis, and quantile normalisation was
   applied to centred data. R2 uses the raw feature-extraction files; the submitter matrix is kept as a check (Table 3).
6. **GEO metadata inconsistencies:**
   - GSE79768's overall design describes 13 AF patients, but the condition field lists 6 SR patients.
   - GSE115574's design states SR n = 15, but 16 SR patient labels exist (SR16, right atrium only). This matches the
     31 patients in the 2025 publication.
   - GSE41177's GEO design mentions only the AF patients.
   - Sex is discordant for {gl(sexdisc) or 'none'}.
   - Genotype-discordant labelled pairs: {gl(disc_pairs.patient_id.tolist()) or 'none'}.
7. **Sample classification.** R1's AF/SR and region labels agree with the GEO fields for every array (checked against
   `sample_patient_map.csv`). {"No exact duplicate arrays exist within any series." if no_ident else "Duplicate arrays found: see Table 1b."}

## Files

| File | Content |
|---|---|
| `00_download.py` | Downloads the public GEO inputs into `raw/` (not version-controlled) |
| `01_audit.py` | Metadata parsing, GSM → patient map, expression identity checks, cross-series overlap, dataset audit |
| `02_de_limma.R` | Normalisation, collapse-before-testing, patient-level limma, duplicateCorrelation sensitivity, GSE62871 |
| `03_meta.R` | Stouffer (weighted and unweighted), BH over 22 genes, metafor REML, heterogeneity, sensitivity analyses |
| `04_build_report.py` | Builds this report from the CSV outputs |
| `first_revision/af_inflammation_DE.csv`, `first_revision/poaf_inflammation_DE.csv` | Results of the first-revision array-level analysis (`geo_de.py`, `geo_de_poaf.py`, commit a4a4f52), read only for the comparison columns |
| `dataset_audit.csv` | One row per series (Table 1/1b) |
| `sample_patient_map.csv` | One row per array: GSM, title, group, region, patient ID, linkage rule, identity checks |
| `identity_pairs.csv`, `cross_dataset_overlap.csv`, `identity_genes_gpl570.csv` | Linkage verification detail |
| `de_GSE41177_genes.csv`, `de_GSE79768_genes.csv`, `de_GSE115574_genes.csv`, `de_GSE62871_genes.csv` | Genome-wide gene-level results (primary and sensitivity columns). GSE41177 p and FDR values are inputs to sensitivity analyses A and B only (series below n = 5). |
| `0*_log.txt` | Console output of the last full run |
| `targets_per_dataset.csv` | 22 target genes × series × analysis |
| `meta_target_genes.csv` | Meta-analysis, PRIMARY and SENS_A–D (long format) |
| `de_summary.csv` | Genome-wide counts per series |

Run order, from this folder: `python 00_download.py`, `python 01_audit.py`, `Rscript 02_de_limma.R`,
`Rscript 03_meta.R`, `python 04_build_report.py`. `00_download.py` fetches the series matrices, platform
tables and the GSE62871 submitter matrix into `raw/`; `01_audit.py` downloads the 16 GSE62871
feature-extraction files into `raw/GSE62871_RAW/` if they are absent.

## References

- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate. *J R Stat Soc B* 57: 289–300.
- Çubukçuoğlu Deniz G et al. (2021). Molecular signatures of human chronic atrial fibrillation in primary mitral
  regurgitation. *Cardiovasc Ther* 2021: 5516185. doi:10.1155/2021/5516185 (GSE115574).
- Çubukçuoğlu Deniz G (2025). Transcriptomic landscape of human left and right atria associated with atrial
  fibrillation. *Anatol J Cardiol* 29: 242–248. doi:10.14744/AnatolJCardiol.2025.5215 (GSE115574).
- Montaigne D et al. (2013). Mitochondrial dysfunction as an arrhythmogenic substrate. *J Am Coll Cardiol* 62:
  1466–1473. doi:10.1016/j.jacc.2013.03.061 (GSE62871).
- Ritchie ME et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies.
  *Nucleic Acids Res* 43: e47. doi:10.1093/nar/gkv007
- Smyth GK, Michaud J, Scott HS (2005). Use of within-array replicate spots for assessing differential expression in
  microarray experiments. *Bioinformatics* 21: 2067–2075. doi:10.1093/bioinformatics/bti270
- Tsai FC et al. (2016). Differential left-to-right atria gene expression ratio in human sinus rhythm and atrial
  fibrillation. *Int J Cardiol* 222: 104–112. doi:10.1016/j.ijcard.2016.07.103 (GSE79768).
- Viechtbauer W (2010). Conducting meta-analyses in R with the metafor package. *J Stat Softw* 36(3): 1–48.
- Whitlock MC (2005). Combining probability from independent tests: the weighted Z-method is superior to Fisher's
  approach. *J Evol Biol* 18: 1368–1373. doi:10.1111/j.1420-9101.2005.00917.x
- Yeh YH et al. (2013). Region-specific gene expression profiles in the left atria of patients with valvular atrial
  fibrillation. *Heart Rhythm* 10: 383–391. doi:10.1016/j.hrthm.2012.11.013 (GSE41177).
- Zaykin DV (2011). Optimally weighted Z-test is a powerful method for combining probabilities in meta-analysis.
  *J Evol Biol* 24: 1836–1841. doi:10.1111/j.1420-9101.2011.02297.x
"""
open("REPORT.md", "w", encoding="utf-8").write(rep)
print(rep[:3000])
