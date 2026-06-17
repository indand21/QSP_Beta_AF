"""
External validation: differential expression of inflammasome / NF-kB / cytokine /
neutrophil genes in human atrial tissue, atrial fibrillation (AF) vs sinus rhythm (SR).

Datasets (all Affymetrix HG-U133 Plus 2.0, GPL570; series-matrix expression is log2):
  GSE41177   left atrial appendage + LA-PV junction; valvular AF vs SR
  GSE79768   paired left + right atrial appendage; AF vs SR
  GSE115574  paired left + right atrium; AF (mitral regurgitation) vs SR

Method: per dataset, per probe, ordinary linear model  expr ~ AF + atrial_region
(vectorised OLS); probe->gene collapse by max mean expression; Benjamini-Hochberg
FDR across all genes; cross-dataset combination by sample-size-weighted Stouffer Z.
No fabrication: every number is computed here from the public GEO matrices.
"""
import urllib.request, gzip, os, re
import numpy as np, pandas as pd
from scipy import stats

RAW = os.path.join(os.path.dirname(__file__), "raw")
os.makedirs(RAW, exist_ok=True)

TARGETS = ["NLRP3","CASP1","PYCARD","IL1B","IL18","AIM2",          # inflammasome
           "NFKB1","RELA","NFKBIA","TLR2","TLR4","MYD88",          # NF-kB axis
           "TNF","IL6","CXCL8","CCL2","VCAM1","ICAM1",             # cytokines/effectors
           "MPO","S100A8","S100A9","FCGR3B"]                       # neutrophil

SERIES = {
 "GSE41177":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE41nnn/GSE41177/matrix/GSE41177_series_matrix.txt.gz",
 "GSE79768":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79768/matrix/GSE79768_series_matrix.txt.gz",
 "GSE115574":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115574/matrix/GSE115574_series_matrix.txt.gz",
}
GPL570_ANNOT = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=data"

def fetch(url, fn):
    if not os.path.exists(fn):
        urllib.request.urlretrieve(url, fn)
    return fn

def fetch_text(url, fn):
    if not os.path.exists(fn):
        req=urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
        data=urllib.request.urlopen(req, timeout=120).read()
        with open(fn,"wb") as f: f.write(data)
    return fn

def load_series(gse):
    fn = fetch(SERIES[gse], os.path.join(RAW, f"{gse}_series_matrix.txt.gz"))
    meta = {}
    with gzip.open(fn,"rt",encoding="utf-8",errors="replace") as f:
        lines = f.read().splitlines()
    titles=[]; chars=[]; src=[]
    data_start=None
    for i,l in enumerate(lines):
        if l.startswith("!Sample_title"):
            titles=[x.strip('"') for x in l.split("\t")[1:]]
        elif l.startswith("!Sample_source_name_ch1"):
            src=[x.strip('"') for x in l.split("\t")[1:]]
        elif l.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip('"') for x in l.split("\t")[1:]])
        elif l.startswith("!series_matrix_table_begin"):
            data_start=i+1; break
    # expression table
    from io import StringIO
    tbl = "\n".join(lines[data_start:])
    tbl = tbl.split("!series_matrix_table_end")[0]
    df = pd.read_csv(StringIO(tbl), sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return titles, src, chars, df

def classify(gse, titles, src, chars):
    n = len(titles); group=[None]*n; region=[None]*n
    if gse=="GSE41177":
        for i,t in enumerate(titles):
            u=t.upper(); group[i]="AF" if u.startswith("AF") else ("SR" if "SINUS" in u else None)
            region[i]="LAA" if "LAA" in u else ("LAPV" if "LAPV" in u else "NA")
    elif gse=="GSE79768":
        cond=None
        for row in chars:
            if any("fibrillation" in v.lower() or "sinus" in v.lower() for v in row): cond=row
        for i in range(n):
            v=cond[i].lower() if cond else titles[i].lower()
            group[i]="AF" if "fibrillation" in v else ("SR" if "sinus" in v else None)
            region[i]="LA" if "left" in titles[i].lower() else ("RA" if "right" in titles[i].lower() else "NA")
    elif gse=="GSE115574":
        for i in range(n):
            s=(src[i] if src else titles[i]).lower(); t=titles[i].upper()
            is_af = ("afib" in s and "non" not in s) or t.startswith("AF")
            group[i]="AF" if is_af else "SR"
            region[i]="LA" if t.endswith("L") else ("RA" if t.endswith("R") else "NA")
    return np.array(group), np.array(region)

def quantile_normalize(Y):
    # Y: probes x samples -> force every sample to share the same value distribution
    order=np.argsort(Y,axis=0)
    ranks_mean=np.sort(Y,axis=0).mean(axis=1)   # mean of sorted values across samples
    Qn=np.empty_like(Y)
    for j in range(Y.shape[1]):
        Qn[order[:,j],j]=ranks_mean
    return Qn

def vectorized_ols(Y, design, af_col):
    # Y: probes x samples ; design: samples x k ; returns beta_af, t, p (df=n-k)
    X=design; n,k=X.shape
    XtX_inv=np.linalg.pinv(X.T@X)
    B=(XtX_inv@X.T)@Y.T            # k x probes
    resid=Y.T - X@B               # n x probes
    dof=n-k
    sigma2=(resid**2).sum(0)/dof  # probes
    se_af=np.sqrt(sigma2*XtX_inv[af_col,af_col])
    beta_af=B[af_col]
    t=beta_af/se_af
    p=2*stats.t.sf(np.abs(t),dof)
    return beta_af, t, p

def bh(p):
    p=np.asarray(p); n=len(p); order=np.argsort(p); ranked=np.empty(n)
    ranked[order]=p[order]*n/(np.arange(n)+1)
    # enforce monotonicity
    out=np.minimum.accumulate(ranked[order][::-1])[::-1]; res=np.empty(n); res[order]=np.minimum(out,1)
    return res

# probe -> gene map for target genes
def target_probe_map():
    fn=fetch_text(GPL570_ANNOT, os.path.join(RAW,"GPL570_table.txt"))
    m={}  # probe -> symbol (only targets)
    tset=set(TARGETS); alias={"IL8":"CXCL8"}
    idx_id=idx_sym=None; header_done=False
    with open(fn,"rt",encoding="utf-8",errors="replace") as f:
        for line in f:
            if not header_done:
                if line.startswith("ID\t"):
                    cols=line.rstrip("\n").split("\t")
                    idx_id=cols.index("ID")
                    idx_sym=cols.index("Gene Symbol")
                    header_done=True
                continue
            parts=line.rstrip("\n").split("\t")
            if len(parts)<=max(idx_id,idx_sym): continue
            sym=parts[idx_sym].strip(); sym=alias.get(sym,sym)
            if sym in tset:
                m[parts[idx_id].strip()]=sym
    return m

print("Building GPL570 target-probe map...")
p2g = target_probe_map()
print(f"  probes mapped to {len(set(p2g.values()))} of {len(TARGETS)} target genes "
      f"({len(p2g)} probes)")
missing=set(TARGETS)-set(p2g.values())
if missing: print("  genes with NO probe on GPL570:", sorted(missing))

per_dataset={}   # gse -> dict gene -> (log2FC, p, fdr, n)
for gse in SERIES:
    titles,src,chars,df = load_series(gse)
    group,region = classify(gse,titles,src,chars)
    keep = np.array([g in ("AF","SR") for g in group])
    g=group[keep]; r=region[keep]; expr=df.loc[:,df.columns[keep]] if df.shape[1]==len(group) else df.iloc[:,np.where(keep)[0]]
    print(f"\n=== {gse} ===  samples used: {keep.sum()}  AF={np.sum(g=='AF')} SR={np.sum(g=='SR')}"
          f"  regions={sorted(set(r))}")
    Y=expr.values.astype(float)
    if np.nanmax(Y)>50:  # linear -> log2
        Y=np.log2(Y+1)
    med_before=np.median(Y[:,g=="AF"].mean(1)-Y[:,g=="SR"].mean(1))
    Y=quantile_normalize(Y)   # remove cross-sample global scale/batch shifts
    med_after=np.median(Y[:,g=="AF"].mean(1)-Y[:,g=="SR"].mean(1))
    print(f"    genome-wide median log2FC(AF-SR): before QN={med_before:+.3f}  after QN={med_after:+.3f}")
    af=(g=="AF").astype(float)
    cols=[np.ones(len(g)), af]
    rlabels=sorted(set(r))
    if len(rlabels)>1:  # region covariate (drop first as reference)
        for rl in rlabels[1:]:
            cols.append((r==rl).astype(float))
    X=np.column_stack(cols)
    beta,t,p = vectorized_ols(Y, X, af_col=1)
    fdr=bh(np.nan_to_num(p,nan=1.0))
    probes=expr.index.values
    res=pd.DataFrame({"probe":probes,"log2FC":beta,"p":p,"fdr":fdr})
    res["gene"]=res["probe"].map(p2g)
    res=res.dropna(subset=["gene"])
    res["meanexpr"]=Y[np.isin(probes,res["probe"])].mean(1) if False else expr.loc[res["probe"]].mean(1).values
    # collapse: per gene, probe with max mean expression
    res=res.sort_values("meanexpr",ascending=False).drop_duplicates("gene")
    per_dataset[gse]={row.gene:(row.log2FC,row.p,row.fdr,int(keep.sum())) for row in res.itertuples()}

# assemble table + Stouffer meta
rows=[]
for gene in TARGETS:
    rec={"gene":gene}
    zs=[]; ns=[]
    for gse in SERIES:
        d=per_dataset[gse].get(gene)
        if d:
            lfc,p,fdr,n=d
            rec[f"{gse}_log2FC"]=round(lfc,3); rec[f"{gse}_FDR"]=f"{fdr:.2e}"
            z=np.sign(lfc)*stats.norm.isf(max(p/2,1e-300)); zs.append(z); ns.append(n)
        else:
            rec[f"{gse}_log2FC"]=np.nan; rec[f"{gse}_FDR"]="no-probe"
    if zs:
        w=np.sqrt(ns); Z=np.sum(w*np.array(zs))/np.sqrt(np.sum(np.array(w)**2))
        rec["meta_Z"]=round(Z,2); rec["meta_p"]=f"{2*stats.norm.sf(abs(Z)):.2e}"
        rec["direction"]="UP in AF" if Z>0 else "DOWN in AF"
    rows.append(rec)
out=pd.DataFrame(rows)
outfn=os.path.join(os.path.dirname(__file__),"af_inflammation_DE.csv")
out.to_csv(outfn,index=False)
pd.set_option("display.width",200,"display.max_columns",20)
print("\n================ TARGET-GENE DIFFERENTIAL EXPRESSION (AF vs SR) ================")
print(out.to_string(index=False))
print(f"\n[saved] {outfn}")
