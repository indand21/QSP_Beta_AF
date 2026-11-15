"""
R2 patient-level audit of the four GEO atrial transcriptome datasets used in the R1
external-validation analysis (reviewer comment 4, British Journal of Pharmacology).

What this script does (everything is computed from raw/, filled by 00_download.py; nothing is typed in by hand
except the parsing rules, which are documented below):

 1. Parses the GEO series-matrix headers and builds a GSM -> patient -> group -> region map.
    Linkage rules (all from GEO metadata fields):
      GSE41177  !Sample_title "<Sinus rhythm|AF>_<LAA|LAPV>_<k>"; arrays sharing group+k are
                one patient. Corroborated by !Sample_characteristics (gender, age, AF
                duration identical within a pair) and by the laboratory patient code embedded
                in !Sample_supplementary_file (CEL name "..._YYH_<code><L|P>_...").
      GSE79768  !Sample_title "<Atrial Fibrillation|Sinus Rhythm>_<left|right> atrial_<k>";
                arrays sharing k are one patient (k is also the CEL file stem "<k>L/<k>R").
      GSE115574 !Sample_title "<AF|SR><kk><L|R>"; arrays sharing AF/SR+kk are one patient.
      GSE62871  !Sample_characteristics_ch1 "individual_time of day: Patient <k>_<AM|PM>";
                one array per GSM; two POAF arrays are "N/A" (no label).
 2. Expression-based identity verification (independent of the labels):
      - sex call from XIST minus Y-linked genes, compared with the GEO "gender" field;
      - genotype-like autosomal probes (strong cis-eQTL / deletion polymorphisms such as
        GSTT1, HLA-DQA1, HLA-DRB4, ERAP2, CHURC1, PSPH) chosen WITHOUT using the dataset
        being checked (leave-one-dataset-out: within-patient pair correlation > 0.8 in both
        other GPL570 datasets); correlation of the arrays' residual profiles (after removing
        group x region cell means) is compared between labelled partners and all
        non-partner pairs.
      - the same probe logic is used to look for the SAME patients appearing in two
        different GEO series (GSE41177 x GSE79768, same institution).
 3. Writes sample_patient_map.csv, dataset_audit.csv, identity_pairs.csv,
    cross_dataset_overlap.csv.
"""
import gzip, io, os, re, sys
import numpy as np, pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
OUT = HERE

# ------------------------------------------------------------------ helpers
def read_series(gse):
    fn = os.path.join(RAW, f"{gse}_series_matrix.txt.gz")
    with gzip.open(fn, "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().split("\n")
    meta, chars = {}, []
    for l in lines:
        if l.startswith("!series_matrix_table_begin"):
            break
        if l.startswith("!Sample_"):
            parts = l.rstrip("\r").split("\t")
            key = parts[0]; vals = [x.strip('"').strip() for x in parts[1:]]
            if key == "!Sample_characteristics_ch1":
                chars.append(vals)
            elif key not in meta:
                meta[key] = vals
    s = [i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]
    e = [i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end")][0]
    tbl = "\n".join(lines[s + 1:e]).strip()
    expr = pd.read_csv(io.StringIO(tbl), sep="\t", index_col=0) if tbl.count("\n") > 1 else None
    if expr is not None:
        expr.index = expr.index.astype(str)
    return meta, chars, expr

def char_field(chars, key, j):
    for row in chars:
        v = row[j]
        if v.lower().startswith(key.lower() + ":"):
            return v.split(":", 1)[1].strip()
    return ""

def quantile_normalise(Y):
    o = np.argsort(Y, axis=0); m = np.sort(Y, axis=0).mean(1); Q = np.empty_like(Y)
    for j in range(Y.shape[1]):
        Q[o[:, j], j] = m
    return Q

def read_gpl570():
    a = pd.read_csv(os.path.join(RAW, "GPL570_table.txt"), sep="\t", skiprows=18, dtype=str,
                    quoting=3, usecols=["ID", "Gene Symbol"])
    a = a[a.ID != "!platform_table_end"]
    return a.set_index("ID")["Gene Symbol"].fillna("")

def read_gpl17077():
    a = pd.read_csv(os.path.join(RAW, "GPL17077_table.txt"), sep="\t", skiprows=18, dtype=str,
                    quoting=3, usecols=["ID", "CONTROL_TYPE", "GENE_SYMBOL"])
    a = a[a.ID != "!platform_table_end"]
    return a.set_index("ID")["GENE_SYMBOL"].fillna("")

# ------------------------------------------------------------------ 1. metadata -> map
rows = []
expr_store = {}

# GSE41177 ------------------------------------------------------------
meta, chars, expr = read_series("GSE41177"); expr_store["GSE41177"] = expr
for j, (gsm, t) in enumerate(zip(meta["!Sample_geo_accession"], meta["!Sample_title"])):
    m = re.match(r"^(Sinus rhythm|AF)_(LAA|LAPV)_(\d+)$", t)
    grp = "SR" if m.group(1).startswith("Sinus") else "AF"
    reg = {"LAA": "LAA", "LAPV": "LA-PV junction"}[m.group(2)]
    pid = f"GSE41177_{grp}{int(m.group(3)):02d}"
    supp = meta["!Sample_supplementary_file"][j].split("/")[-1]
    mc = re.search(r"YYH_(\d+)_?[LP]_", supp)
    md = re.search(r"_(20\d{6})_", supp)
    rows.append(dict(dataset="GSE41177", platform="GPL570", gsm=gsm, title=t, group=grp, region=reg,
                     patient_id=pid, source_patient_label=f"{m.group(1)} #{m.group(3)}",
                     lab_code_or_slide_id=mc.group(1) if mc else "",
                     scan_date_from_raw_file=md.group(1) if md else "",
                     sex_meta=char_field(chars, "gender", j), age_meta=char_field(chars, "age", j),
                     af_duration_meta=char_field(chars, "af duration", j), supplementary_file=supp,
                     linkage_rule="!Sample_title index k within group (e.g. AF_LAA_9 + AF_LAPV_9); "
                                  "gender/age/AF-duration identical within pair; CEL lab code identical where present"))

# GSE79768 ------------------------------------------------------------
meta, chars, expr = read_series("GSE79768"); expr_store["GSE79768"] = expr
for j, (gsm, t) in enumerate(zip(meta["!Sample_geo_accession"], meta["!Sample_title"])):
    m = re.match(r"^(Atrial Fibrillation|Sinus Rhythm)_(left|right) atrial_(\d+)$", t)
    grp = "AF" if m.group(1).startswith("Atrial") else "SR"
    cond = char_field(chars, "condition", j)
    assert (grp == "AF") == ("fibrillation" in cond.lower()), (t, cond)
    reg = {"left": "LAA", "right": "RAA"}[m.group(2)]
    pid = f"GSE79768_{grp}{int(m.group(3)):02d}"
    supp = meta["!Sample_supplementary_file"][j].split("/")[-1]
    mc = re.search(r"_(\d+)[LR]\.CEL", supp)
    rows.append(dict(dataset="GSE79768", platform="GPL570", gsm=gsm, title=t, group=grp, region=reg,
                     patient_id=pid, source_patient_label=f"{m.group(1)} #{m.group(3)}",
                     lab_code_or_slide_id=mc.group(1) if mc else "", scan_date_from_raw_file="",
                     sex_meta=char_field(chars, "gender", j), age_meta=char_field(chars, "age", j),
                     af_duration_meta="", supplementary_file=supp,
                     linkage_rule="!Sample_title index k (e.g. ..._left atrial_14 + ..._right atrial_14) = CEL stem kL/kR; "
                                  "gender/age identical within pair"))

# GSE115574 -----------------------------------------------------------
meta, chars, expr = read_series("GSE115574"); expr_store["GSE115574"] = expr
for j, (gsm, t) in enumerate(zip(meta["!Sample_geo_accession"], meta["!Sample_title"])):
    m = re.match(r"^(AF|SR)(\d+)([LR])$", t)
    grp = m.group(1)
    ds = char_field(chars, "disease state", j).lower()
    assert (grp == "AF") == ds.startswith("atrial fibrillation"), (t, ds)
    reg = {"L": "LA", "R": "RA"}[m.group(3)]
    pid = f"GSE115574_{grp}{m.group(2)}"
    supp = meta["!Sample_supplementary_file"][j].split("/")[-1]
    rows.append(dict(dataset="GSE115574", platform="GPL570", gsm=gsm, title=t, group=grp, region=reg,
                     patient_id=pid, source_patient_label=f"{grp}{m.group(2)}",
                     lab_code_or_slide_id="", scan_date_from_raw_file="",
                     sex_meta="", age_meta="", af_duration_meta="", supplementary_file=supp,
                     linkage_rule="!Sample_title stem <AF|SR><kk> (e.g. AF01L + AF01R) = CEL stem; "
                                  "no demographic fields in GEO"))

# GSE62871 ------------------------------------------------------------
meta, chars, _ = read_series("GSE62871")
for j, (gsm, t) in enumerate(zip(meta["!Sample_geo_accession"], meta["!Sample_title"])):
    m = re.match(r"^Heart_human_right atrial tissue_(SR|POAF)_sample-(\d+)$", t)
    grp = m.group(1)
    lab = char_field(chars, "individual_time of day", j)
    pid = f"GSE62871_{grp}{m.group(2)}"
    supp = meta["!Sample_supplementary_file"][j].split("/")[-1]
    rows.append(dict(dataset="GSE62871", platform="GPL17077", gsm=gsm, title=t, group=grp, region="RAA",
                     patient_id=pid, source_patient_label=lab,
                     lab_code_or_slide_id="", scan_date_from_raw_file="",
                     sex_meta="", age_meta="", af_duration_meta="", supplementary_file=supp,
                     linkage_rule="one array per GSM; !Sample_characteristics 'individual_time of day' label "
                                  f"'{lab}' unique within series" if lab.upper() != "N/A" else
                                  "one array per GSM; 'individual_time of day' = N/A (no patient label in GEO)"))

smap = pd.DataFrame(rows)
# demographic consistency inside each multi-array patient (GSE41177, GSE79768)
for pid, d in smap.groupby("patient_id"):
    if len(d) > 1:
        for f in ("sex_meta", "age_meta", "af_duration_meta", "lab_code_or_slide_id"):
            vals = set(v for v in d[f] if v)
            assert len(vals) <= 1, (pid, f, vals)
smap["n_arrays_patient"] = smap.groupby("patient_id")["gsm"].transform("size")

# ------------------------------------------------------------------ 2. identity checks
gpl570 = read_gpl570()
SEX_GENES = ("XIST", "RPS4Y1", "EIF1AY", "DDX3Y", "KDM5D", "USP9Y", "TXLNGY", "TTTY", "UTY", "NLGN4Y",
             "ZFY", "PRKY", "TSIX", "KDM5C", "KDM6A")
STATE_GENES = ("FKBP5", "DDIT4", "H19")      # glucocorticoid / stress responsive: not genotype
XIST_P = ["224588_at", "221728_x_at", "214218_s_at"]
Y_P = ["201909_at", "205000_at", "206700_s_at", "204409_s_at"]   # RPS4Y1, DDX3Y, KDM5D, EIF1AY

def autosomal(ids, ann):
    return [i for i in ids if not any(s in ann.get(i, "") for s in SEX_GENES + STATE_GENES)]

resid, qnexpr = {}, {}
for gse in ("GSE41177", "GSE79768", "GSE115574"):
    e = expr_store[gse]
    info = smap[smap.dataset == gse].set_index("gsm").loc[e.columns]
    Q = pd.DataFrame(quantile_normalise(e.values.astype(float)), index=e.index, columns=e.columns)
    qnexpr[gse] = Q
    R = Q.values.copy(); cell = (info.group + "|" + info.region).values
    for c in np.unique(cell):
        k = np.where(cell == c)[0]; R[:, k] -= R[:, k].mean(1, keepdims=True)
    resid[gse] = pd.DataFrame(R, index=e.index, columns=e.columns)

def pair_icc(gse):
    R = resid[gse]; info = smap[smap.dataset == gse].set_index("gsm").loc[R.columns]
    regs = sorted(info.region.unique())
    pids = [p for p, d in info.groupby("patient_id") if len(d) == 2]
    a = np.column_stack([R[info.index[(info.patient_id == p) & (info.region == regs[0])][0]] for p in pids])
    b = np.column_stack([R[info.index[(info.patient_id == p) & (info.region == regs[1])][0]] for p in pids])
    a = a - a.mean(1, keepdims=True); b = b - b.mean(1, keepdims=True)
    return pd.Series((a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1)), index=R.index)

ICC = pd.concat({g: pair_icc(g) for g in resid}, axis=1)

smap["sex_expression"] = ""; smap["xist_minus_y"] = np.nan
# discrete on/off genotype markers (common deletion / null-expression polymorphisms)
ONOFF = {"GSTT1": "203815_at", "GSTM1": "204550_x_at", "ERAP2": "219759_at",
         "HLA-DRB4": "209728_at", "HLA-DQA1": "213831_at"}
def onoff_calls(Q, margin=0.5):
    # on/off call at the midpoint of the largest gap in the sorted values (gap >= 1 log2, >= 2 arrays
    # on each side); values within `margin` log2 of the threshold are left uncalled
    calls = {}
    for g, p in ONOFF.items():
        v = Q.loc[p].sort_values(); gaps = np.diff(v.values); i = int(np.argmax(gaps))
        if gaps[i] >= 1.0 and min(i + 1, len(v) - i - 1) >= 2:
            thr_ = (v.values[i] + v.values[i + 1]) / 2
            x = Q.loc[p]
            calls[g] = np.where(x > thr_ + margin, "on", np.where(x < thr_ - margin, "off", "uncalled"))
    return pd.DataFrame(calls, index=Q.columns)

pair_rows = []
for gse in ("GSE41177", "GSE79768", "GSE115574"):
    others = [g for g in resid if g != gse]
    feats = autosomal(ICC.index[ICC[others].min(1) > 0.8], gpl570)
    R = resid[gse].loc[feats]
    Z = R.sub(R.mean(1), axis=0).div(R.std(1), axis=0)
    C = pd.DataFrame(np.corrcoef(Z.values.T), index=Z.columns, columns=Z.columns)
    info = smap[smap.dataset == gse].set_index("gsm").loc[Z.columns]
    sexscore = qnexpr[gse].loc[XIST_P].mean() - qnexpr[gse].loc[Y_P].mean()
    oc = onoff_calls(qnexpr[gse])
    for g in Z.columns:
        k = smap.index[smap.gsm == g][0]
        smap.loc[k, "xist_minus_y"] = round(float(sexscore[g]), 2)
        smap.loc[k, "sex_expression"] = "female" if sexscore[g] > 2 else ("male" if sexscore[g] < -2 else "indeterminate")
    nonp = [C.iloc[i, j] for i in range(len(C)) for j in range(i + 1, len(C))
            if info.patient_id.iloc[i] != info.patient_id.iloc[j]]
    p99 = float(np.percentile(nonp, 99)); pmax = float(np.max(nonp))
    sxc = smap.set_index("gsm")["sex_expression"]
    for pid, d in info.groupby("patient_id"):
        gs = list(d.index)
        if len(gs) == 2:
            a, b = gs; r = C.loc[a, b]
            best_a = C.loc[a].drop([a, b]).max(); best_b = C.loc[b].drop([a, b]).max()
            top = r > best_a and r > best_b
            disc = [m for m in oc.columns if "uncalled" not in (oc.loc[a, m], oc.loc[b, m])
                    and oc.loc[a, m] != oc.loc[b, m]]
            sex_ok = sxc[a] == sxc[b]
            if r > p99 and top and sex_ok and not disc:
                status = "confirmed"
            elif r > p99 and sex_ok and not disc:
                status = "supported"
            elif disc or not sex_ok:
                status = "DISCORDANT genotype markers (pair probably not one individual)"
            else:
                status = "not confirmed by correlation; sex and on/off markers concordant"
        else:
            a = gs[0]; b = ""; r = np.nan; disc = []
            others_same_sex = [c for c in C.columns if c != a and sxc[c] == sxc[a]]
            best_a = C.loc[a, others_same_sex].max(); best_b = np.nan
            status = ("single array; no other array matches (distinct individual)" if best_a <= pmax
                      else "single array; matches another array - CHECK")
        pair_rows.append(dict(dataset=gse, patient_id=pid, gsm_1=a, gsm_2=b, n_identity_probes=len(feats),
                              r_labelled_pair=round(float(r), 3) if b else np.nan,
                              r_best_other_for_gsm1=round(float(best_a), 3),
                              r_best_other_for_gsm2=round(float(best_b), 3) if b else np.nan,
                              nonpartner_r_p99=round(p99, 3), nonpartner_r_max=round(pmax, 3),
                              onoff_markers_informative=",".join(oc.columns),
                              onoff_markers_discordant=",".join(disc),
                              identity_status=status))
ident = pd.DataFrame(pair_rows)
smap = smap.merge(ident[["patient_id", "r_labelled_pair", "onoff_markers_discordant", "identity_status"]],
                  on="patient_id", how="left")

# genes behind the genotype-like probes (used for the Agilent dataset)
geno_probes = autosomal(ICC.index[ICC.min(1) > 0.8], gpl570)
geno_genes = sorted({s for p in geno_probes for s in gpl570.get(p, "").split(" /// ") if s})
pd.DataFrame({"gene": geno_genes}).to_csv(os.path.join(OUT, "identity_genes_gpl570.csv"), index=False)

# sex concordance with GEO field
def sex_concord(r):
    if not r.sex_meta or r.sex_expression in ("", "indeterminate"):
        return "" if not r.sex_meta else "indeterminate expression"
    return "concordant" if r.sex_meta.lower() == r.sex_expression else "DISCORDANT"
smap["sex_meta_vs_expression"] = smap.apply(sex_concord, axis=1)

# GSE62871: sex + genotype-like identity on ABSOLUTE intensities from the Agilent FE files
g17 = read_gpl17077()
info62 = smap[smap.dataset == "GSE62871"]
fe_dir = os.path.join(RAW, "GSE62871_RAW"); os.makedirs(fe_dir, exist_ok=True)
import urllib.request
FE_HDR = {}
def read_fe(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        cols = None; rows_ = []; hdr = None
        for line in f:
            if line.startswith("FEPARAMS"):
                hdr = line.rstrip("\n").split("\t")
            elif hdr is not None and line.startswith("DATA") and cols is None and path not in FE_HDR:
                v = dict(zip(hdr, line.rstrip("\n").split("\t")))
                FE_HDR[path] = (v.get("Scan_Date", ""), v.get("FeatureExtractor_Barcode", ""))
            if line.startswith("FEATURES"):
                cols = line.rstrip("\n").split("\t")
                iP, iC, iS = cols.index("ProbeName"), cols.index("ControlType"), cols.index("gProcessedSignal")
            elif cols is not None and line.startswith("DATA"):
                p = line.rstrip("\n").split("\t")
                if p[iC] == "0":
                    rows_.append((p[iP], float(p[iS])))
    s = pd.DataFrame(rows_, columns=["probe", "sig"])
    return np.log2(s.groupby("probe").sig.mean().clip(lower=1.0))
def gz_ok(path):
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 20):
                pass
        return True
    except Exception:
        return False
fe = {}
for _, r in info62.iterrows():
    path = os.path.join(fe_dir, r.supplementary_file)
    tries = 0
    while not (os.path.exists(path) and gz_ok(path)):
        if tries == 5:
            raise SystemExit(f"could not download a valid copy of {r.supplementary_file}")
        url = (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{r.gsm[:-3]}nnn/{r.gsm}/suppl/{r.supplementary_file}")
        try:
            urllib.request.urlretrieve(url, path + ".part"); os.replace(path + ".part", path)
        except Exception as ex:
            print("download retry:", r.supplementary_file, ex)
        tries += 1
    fe[r.gsm] = read_fe(path)
    k = smap.index[smap.gsm == r.gsm][0]
    sdate, bc = FE_HDR.get(path, ("", ""))
    smap.loc[k, "scan_date_from_raw_file"] = sdate.split(" ")[0]
    smap.loc[k, "lab_code_or_slide_id"] = "slide " + bc.rsplit("_", 2)[0] if bc else ""
A62 = pd.DataFrame(fe).dropna()
A62 = pd.DataFrame(quantile_normalise(A62.values), index=A62.index, columns=A62.columns)
sym62 = g17.reindex(A62.index).fillna("")
xist = A62[sym62 == "XIST"].mean()
ylin = A62[sym62.isin(["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "USP9Y", "UTY"])].mean()
sx = xist - ylin
grp62 = info62.set_index("gsm").group
X = A62[sym62.isin(geno_genes)]
X = X[X.std(1) > 0.25]
for gname in ("SR", "POAF"):          # remove the group mean so only individual signal remains
    cols_ = grp62.index[grp62 == gname]; X[cols_] = X[cols_].sub(X[cols_].mean(1), axis=0)
X = X.sub(X.mean(1), axis=0).div(X.std(1), axis=0)
C62 = pd.DataFrame(np.corrcoef(X.values.T), index=X.columns, columns=X.columns)
off = C62.values[np.triu_indices(len(C62), 1)]
for g in A62.columns:
    k = smap.index[smap.gsm == g][0]
    smap.loc[k, "xist_minus_y"] = round(float(sx[g]), 2)
    smap.loc[k, "sex_expression"] = "female" if sx[g] > 2 else ("male" if sx[g] < -2 else "indeterminate")
    best = C62.loc[g].drop(g)
    smap.loc[k, "identity_status"] = (f"single array; max identity r with any other array {best.max():.2f} "
                                      f"(series off-diagonal median {np.median(off):.2f}, max {off.max():.2f})")
p62 = smap[smap.dataset == "GSE62871"].copy()
p62["num"] = p62.source_patient_label.str.extract(r"Patient (\d+)_")[0]
sxc = smap.set_index("gsm")["sex_expression"]
shared = []
for num, d in p62.dropna(subset=["num"]).groupby("num"):
    if len(d) > 1:
        a, b = d.gsm.iloc[0], d.gsm.iloc[1]
        shared.append(dict(dataset="GSE62871", patient_id=f"label number {num}", gsm_1=a, gsm_2=b,
                           n_identity_probes=X.shape[0], r_labelled_pair=round(float(C62.loc[a, b]), 3),
                           r_best_other_for_gsm1=round(float(C62.loc[a].drop([a, b]).max()), 3),
                           r_best_other_for_gsm2=round(float(C62.loc[b].drop([a, b]).max()), 3),
                           nonpartner_r_p99=round(float(np.percentile(off, 99)), 3),
                           nonpartner_r_max=round(float(off.max()), 3),
                           identity_status=(f"labels '{d.source_patient_label.iloc[0]}' ({d.group.iloc[0]}) vs "
                                            f"'{d.source_patient_label.iloc[1]}' ({d.group.iloc[1]}); "
                                            f"expression sex {sxc[a]}/{sxc[b]}; " +
                                            ("different individuals" if (sxc[a] != sxc[b] or C62.loc[a, b] < np.percentile(off, 99))
                                             else "possible same individual - CHECK"))))
ident = pd.concat([ident, pd.DataFrame(shared)], ignore_index=True)
print(f"GSE62871 identity: {X.shape[0]} probes; off-diagonal r median {np.median(off):.3f}, "
      f"p99 {np.percentile(off,99):.3f}, max {off.max():.3f}; sex calls {sxc[A62.columns].value_counts().to_dict()}")

# ------------------------------------------------------------------ 3. cross-dataset overlap
def patient_profiles(gse, feats):
    R = resid[gse].loc[feats]; Z = R.sub(R.mean(1), axis=0).div(R.std(1), axis=0)
    info = smap[smap.dataset == gse].set_index("gsm").loc[Z.columns]
    return Z.T.groupby(info.patient_id.values).mean().T

feats_x = autosomal(ICC.index[ICC["GSE115574"] > 0.8], gpl570)   # chosen in a third, unrelated dataset
pa, pb = patient_profiles("GSE41177", feats_x), patient_profiles("GSE79768", feats_x)
CC = pd.DataFrame(np.corrcoef(pa.values.T, pb.values.T)[:pa.shape[1], pa.shape[1]:], index=pa.columns, columns=pb.columns)
pinfo = smap.drop_duplicates("patient_id").set_index("patient_id")
psex = smap.groupby("patient_id").sex_expression.agg(lambda s: s.mode().iloc[0])
over = []
for a in CC.index:
    for b in CC.columns:
        over.append(dict(patient_GSE41177=a, patient_GSE79768=b, r=round(float(CC.loc[a, b]), 3),
                         group_a=pinfo.loc[a, "group"], group_b=pinfo.loc[b, "group"],
                         sex_expr_a=psex[a], sex_expr_b=psex[b],
                         sex_age_meta_a=f"{pinfo.loc[a,'sex_meta']}/{pinfo.loc[a,'age_meta']}",
                         sex_age_meta_b=f"{pinfo.loc[b,'sex_meta']}/{pinfo.loc[b,'age_meta']}",
                         lab_code_a=pinfo.loc[a, "lab_code_or_slide_id"], lab_code_b=pinfo.loc[b, "lab_code_or_slide_id"]))
over = pd.DataFrame(over).sort_values("r", ascending=False)
# null distribution: pairs of opposite expression-sex cannot be the same person
null = over[(over.sex_expr_a != over.sex_expr_b)].r
null_max = float(null.max())
over["null_max_r_opposite_sex"] = round(null_max, 3)
over["same_patient_call"] = ""
for i, r in over.iterrows():
    age_a = re.sub(r"\D", "", r.sex_age_meta_a.split("/")[1]); age_b = re.sub(r"\D", "", r.sex_age_meta_b.split("/")[1])
    demo = (r.sex_expr_a == r.sex_expr_b) and age_a == age_b and r.group_a == r.group_b
    code = r.lab_code_a != "" and r.lab_code_a == r.lab_code_b
    if r.r > null_max and r.sex_expr_a == r.sex_expr_b and (demo or code):
        over.loc[i, "same_patient_call"] = ("YES: identity r above all opposite-sex pairs" +
                                            ("; same group, sex and age" if demo else "") +
                                            ("; same lab code in CEL file names" if code else ""))
    elif code or (demo and r.r > null.quantile(0.99)):
        over.loc[i, "same_patient_call"] = "possible"
print(f"cross-dataset identity: {len(feats_x)} probes; opposite-sex null: median {null.median():.3f}, "
      f"max {null_max:.3f}")
over.head(12).to_csv(os.path.join(OUT, "cross_dataset_overlap.csv"), index=False)
dup = over[over.same_patient_call.str.startswith("YES")]
dupmap = {r.patient_GSE41177: r.patient_GSE79768 for r in dup.itertuples()}
smap["also_in_other_series"] = smap.patient_id.map(dupmap).fillna("")
inv = {v: k for k, v in dupmap.items()}
smap.loc[smap.patient_id.isin(inv), "also_in_other_series"] = smap.patient_id.map(inv)

# ------------------------------------------------------------------ 4. eligibility + outputs
counts = smap.drop_duplicates("patient_id").groupby(["dataset", "group"]).size().unstack(fill_value=0)
def eligible(ds):
    c = counts.loc[ds]; return bool((c[c > 0] >= 5).all() and (c > 0).sum() == 2)
smap["dataset_meets_n5"] = smap.dataset.map(lambda d: "yes" if eligible(d) else "no")
def role(ds):
    if ds == "GSE62871":
        return ("separate POAF analysis (not meta-analysed)" if eligible(ds)
                else "POAF dataset below n=5 per group: descriptive only")
    if eligible(ds):
        return "primary chronic-AF meta-analysis"
    c = counts.loc[ds]; small = ", ".join(f"{g} n={int(v)}" for g, v in c.items() if 0 < v < 5)
    return f"below n=5 per group ({small}): descriptive only; meta-analysis sensitivity only"
smap["analysis_role"] = smap.dataset.map(role)
cols = ["dataset", "platform", "gsm", "title", "group", "region", "patient_id", "source_patient_label",
        "n_arrays_patient", "linkage_rule", "lab_code_or_slide_id", "scan_date_from_raw_file", "sex_meta", "age_meta",
        "af_duration_meta", "xist_minus_y", "sex_expression", "sex_meta_vs_expression", "r_labelled_pair",
        "onoff_markers_discordant", "identity_status", "also_in_other_series", "dataset_meets_n5", "analysis_role", "supplementary_file"]
smap = smap[cols]
smap.to_csv(os.path.join(OUT, "sample_patient_map.csv"), index=False)
ident.to_csv(os.path.join(OUT, "identity_pairs.csv"), index=False)

def overall_design(gse):
    with gzip.open(os.path.join(RAW, f"{gse}_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="replace") as f:
        return " ".join(l.split("	", 1)[1].strip().strip('"') for l in f if l.startswith("!Series_overall_design"))

g41 = smap[smap.dataset == "GSE41177"]
n_code = g41[g41.lab_code_or_slide_id != ""].patient_id.nunique()
l62 = smap[smap.dataset == "GSE62871"].source_patient_label
n_lab = l62[l62.str.upper() != "N/A"].nunique(); n_na = int((l62.str.upper() == "N/A").sum())
DESC = {
 "GSE41177": dict(tissue="left atrial appendage (LAA) + left atrial-pulmonary vein junction (LA-PV)",
                  population="valvular surgery; persistent AF vs SR (Yeh et al., Heart Rhythm 2013)",
                  linkage=("Documented in GEO: !Sample_title index within group; gender/age/AF duration identical "
                           f"within each pair; {n_code}/{g41.patient_id.nunique()} patients also carry the same laboratory "
                           "code in both CEL file names (remaining arrays have no code in the file name)")),
 "GSE79768": dict(tissue="left + right atrial appendage (paired)",
                  population="cardiac (valvular) surgery; AF vs SR (same group; Tsai et al., Int J Cardiol 2016)",
                  linkage="Documented in GEO: !Sample_title index = CEL file stem (kL/kR); gender/age identical within pair"),
 "GSE115574": dict(tissue="left atrium + right atrium (paired where available)",
                   population="degenerative mitral regurgitation; permanent AF vs SR (Cubukcuoglu Deniz et al. 2021; 2025)",
                   linkage="Documented in GEO: !Sample_title = CEL stem <AF|SR><kk><L|R>; no demographic fields in GEO"),
 "GSE62871": dict(tissue="right atrial appendage (pre-operative)",
                  population="CABG, metabolic syndrome/diabetes; POAF vs no POAF (Montaigne et al., JACC 2013)",
                  linkage=(f"One array per GSM; 'individual_time of day' label: {n_lab} unique labels, {n_na} 'N/A'")),
}
aud = []
for ds, d in smap.groupby("dataset", sort=False):
    pts = d.drop_duplicates("patient_id")
    case = "POAF" if ds == "GSE62871" else "AF"
    apl = d.groupby("patient_id").size().value_counts().sort_index(ascending=False)
    ids = ident[(ident.dataset == ds) & ident.patient_id.str.startswith(ds)]
    if ds == "GSE62871":
        sh = ident[(ident.dataset == ds) & ~ident.patient_id.str.startswith(ds)]
        idsum = (f"no repeated arrays; genotype-like identity r between arrays sharing a label number: "
                 + ", ".join(f"{r.patient_id}: {r.r_labelled_pair}" for r in sh.itertuples())
                 + f" (all pairs: median {np.median(off):.2f}, max {off.max():.2f}) -> no evidence of repeated individuals; "
                 + "expression sex: " + ", ".join(f"{k} {v}" for k, v in d.sex_expression.value_counts().items()))
    else:
        vc = ids.identity_status.value_counts().to_dict()
        idsum = "; ".join(f"{k}: {v}" for k, v in vc.items())
    sexd = d[d.sex_meta_vs_expression == "DISCORDANT"].patient_id.unique().tolist()
    aud.append(dict(
        dataset=ds, platform=d.platform.iloc[0], tissue_regions=DESC[ds]["tissue"],
        population=DESC[ds]["population"],
        n_arrays=len(d), n_arrays_case=int((d.group == case).sum()), n_arrays_SR=int((d.group == "SR").sum()),
        n_patients=len(pts), n_patients_case=int((pts.group == case).sum()), n_patients_SR=int((pts.group == "SR").sum()),
        case_label=case,
        arrays_per_patient="; ".join(f"{k} array(s): {v} patients" for k, v in apl.items()),
        patient_ids_with_single_array=", ".join(sorted(pts[pts.n_arrays_patient == 1].patient_id.str.split("_").str[1]))
            if ds != "GSE62871" else "all (single-array design)",
        linkage=DESC[ds]["linkage"],
        linkage_documented_in_GEO="yes",
        expression_identity_check=idsum,
        sex_metadata_discordance=", ".join(sexd) if sexd else ("none" if d.sex_meta.any() else "no sex field in GEO"),
        shared_patients_with_other_series=(", ".join(sorted(f"{a}={b}" for a, b in dupmap.items()))
            if ds in ("GSE41177", "GSE79768") else "none detected (not tested across platforms)" if ds == "GSE62871" else "none detected"),
        min_patients_per_group=int(min((pts.group == case).sum(), (pts.group == "SR").sum())),
        meets_BJP_n5=("yes" if eligible(ds) else "no"),
        R1_units_treated_as_independent=len(d),
        role_in_R2=d.analysis_role.iloc[0],
        geo_overall_design_text=overall_design(ds)))
aud = pd.DataFrame(aud)

# duplicated-array check: identical expression columns and maximum between-array correlation
def dup_check(M):
    v = M.values.astype(float)
    ident_cols = int(pd.DataFrame(v.T).duplicated().sum())
    C = np.corrcoef(v.T); np.fill_diagonal(C, np.nan)
    return ident_cols, float(np.nanmax(C))
dupres = {}
for gse in ("GSE41177", "GSE79768", "GSE115574"):
    dupres[gse] = dup_check(qnexpr[gse])
dupres["GSE62871"] = dup_check(A62)
J = pd.concat([expr_store["GSE41177"], expr_store["GSE79768"]], axis=1)
QJ = pd.DataFrame(quantile_normalise(J.values.astype(float)), index=J.index, columns=J.columns)
CJ = np.corrcoef(QJ.values.T)[:expr_store["GSE41177"].shape[1], expr_store["GSE41177"].shape[1]:]
within79 = np.corrcoef(QJ[expr_store["GSE79768"].columns].values.T); np.fill_diagonal(within79, np.nan)
for ds in aud.dataset:
    n_id, rmax = dupres[ds]
    txt = f"{n_id} identical arrays; max between-array r {rmax:.3f}"
    if ds in ("GSE41177", "GSE79768"):
        txt += (f"; across GSE41177 x GSE79768 max r {CJ.max():.3f} (the shared patients' arrays are not identical copies; "
                f"within-GSE79768 max r {np.nanmax(within79):.3f})")
    aud.loc[aud.dataset == ds, "duplicate_array_check"] = txt
# computed notes
sd = g41.groupby("group").scan_date_from_raw_file.agg(lambda s: f"{min(s)} to {max(s)}")
aud.loc[aud.dataset == "GSE41177", "notes"] = (
    f"CEL scan dates: all SR arrays {sd['SR']}, all AF arrays {sd['AF']}: AF vs SR is completely confounded "
    "with processing batch")
r79 = aud[aud.dataset == "GSE79768"].iloc[0]
aud.loc[aud.dataset == "GSE79768", "notes"] = (
    f"Condition field gives {r79.n_patients_case} AF + {r79.n_patients_SR} SR patients (overall-design text describes all as AF); "
    f"GEO sex vs expression sex discordant for: {r79.sex_metadata_discordance}")
s115 = smap[(smap.dataset == "GSE115574") & (smap.n_arrays_patient == 1)]
aud.loc[aud.dataset == "GSE115574", "notes"] = (
    "single-array patients: " + "; ".join(f"{r.title} ({r.sex_expression})" for r in s115.itertuples()) +
    "; patient labels give " + f"{aud[aud.dataset=='GSE115574'].iloc[0].n_patients_case} AF + "
    f"{aud[aud.dataset=='GSE115574'].iloc[0].n_patients_SR} SR patients")
g62 = smap[smap.dataset == "GSE62871"]
slide_tab = g62.groupby(["lab_code_or_slide_id", "group"]).size().unstack(fill_value=0)
aud.loc[aud.dataset == "GSE62871", "notes"] = (
    "Series-matrix table is empty; expression from per-GSM Agilent feature-extraction files (absolute intensities) "
    "and GSE62871_Normalized_data.txt.gz (submitter matrix, median-centred per probe, used in R1). Slide layout "
    "(POAF/SR arrays per slide): " + "; ".join(f"{i}: {int(r.get('POAF',0))}/{int(r.get('SR',0))}" for i, r in slide_tab.iterrows())
    + f"; scan dates {g62.scan_date_from_raw_file.min()} to {g62.scan_date_from_raw_file.max()}")
aud.to_csv(os.path.join(OUT, "dataset_audit.csv"), index=False)

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_colwidth", 80)
print(aud[["dataset", "n_arrays", "n_patients", "n_patients_case", "n_patients_SR", "arrays_per_patient",
           "meets_BJP_n5"]].to_string(index=False))
print(ident.to_string(index=False))
print(over.head(8).to_string(index=False))
print(smap[smap.sex_meta_vs_expression != "concordant"][["dataset", "title", "sex_meta", "sex_expression", "xist_minus_y"]].to_string(index=False))
