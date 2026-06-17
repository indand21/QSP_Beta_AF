"""
POAF-specific external validation: differential expression of the inflammasome /
NF-kB / cytokine / neutrophil gene set in GSE62871 — human RIGHT atrial tissue,
pre-operatively sampled from diabetic cardiac-surgery patients, comparing those who
subsequently developed post-operative AF (POAF, n=7) vs those who stayed in sinus
rhythm (SR, n=9). Agilent SurePrint G3 Human GE v2 (GPL17077); single-channel.

Method matches geo_de.py: log2 if needed -> quantile normalize -> per-probe OLS
(POAF effect) -> BH FDR across genes -> probe->gene collapse by max mean expression.
Caveats: pre-operative (not POAF-active) tissue; all patients diabetic; n=16; RAA only.
"""
import urllib.request, gzip, os
import numpy as np, pandas as pd
from io import StringIO
from scipy import stats

RAW = os.path.join(os.path.dirname(__file__), "raw")
TARGETS = ["NLRP3","CASP1","PYCARD","IL1B","IL18","AIM2",
           "NFKB1","RELA","NFKBIA","TLR2","TLR4","MYD88",
           "TNF","IL6","CXCL8","CCL2","VCAM1","ICAM1",
           "MPO","S100A8","S100A9","FCGR3B"]
SERIES="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62871/matrix/GSE62871_series_matrix.txt.gz"
ANNOT="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17077&targ=self&form=text&view=data"

def fetch(url,fn,text=False):
    if not os.path.exists(fn):
        if text:
            req=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"})
            open(fn,"wb").write(urllib.request.urlopen(req,timeout=120).read())
        else:
            urllib.request.urlretrieve(url,fn)
    return fn

def quantile_normalize(Y):
    order=np.argsort(Y,axis=0); rm=np.sort(Y,axis=0).mean(1); Q=np.empty_like(Y)
    for j in range(Y.shape[1]): Q[order[:,j],j]=rm
    return Q

def bh(p):
    p=np.asarray(p);n=len(p);o=np.argsort(p);r=np.empty(n);r[o]=p[o]*n/(np.arange(n)+1)
    out=np.minimum.accumulate(r[o][::-1])[::-1];res=np.empty(n);res[o]=np.minimum(out,1);return res

# target probe map (GPL17077)
fn=fetch(ANNOT, os.path.join(RAW,"GPL17077_table.txt"), text=True)
p2g={}; tset=set(TARGETS); alias={"IL8":"CXCL8"}; hd=False; idx_id=idx_sym=None
with open(fn,encoding="utf-8",errors="replace") as f:
    for line in f:
        if not hd:
            if line.startswith("ID\t"):
                cols=line.rstrip("\n").split("\t"); idx_id=cols.index("ID"); idx_sym=cols.index("GENE_SYMBOL"); hd=True
            continue
        p=line.rstrip("\n").split("\t")
        if len(p)<=max(idx_id,idx_sym): continue
        s=alias.get(p[idx_sym].strip(),p[idx_sym].strip())
        if s in tset: p2g[p[idx_id].strip()]=s
print(f"GPL17077: mapped {len(set(p2g.values()))}/{len(TARGETS)} target genes ({len(p2g)} probes)")
miss=set(TARGETS)-set(p2g.values())
if miss: print("  no probe for:", sorted(miss))

# load normalized supplementary matrix (series matrix table is empty for this Agilent series)
NORM="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62871/suppl/GSE62871_Normalized_data.txt.gz"
fn=fetch(NORM, os.path.join(RAW,"GSE62871_Normalized_data.txt.gz"), text=True)
df=pd.read_csv(fn,sep="\t",index_col=0)
df.index=df.index.astype(str)
grp=np.array(["POAF" if "POAF" in c.upper() else "SR" for c in df.columns])
print(f"GSE62871: n={len(grp)}  POAF={np.sum(grp=='POAF')}  SR={np.sum(grp=='SR')}")
# map row id (e.g. 'A_23_P117082|50865' or 'A_33_P..,A_23_P..|geneid') -> target symbol via GPL17077 probe map
def rid_to_gene(rid):
    probes=str(rid).split("|")[0].strip('"').split(",")
    for pr in probes:
        s=p2g.get(pr.strip())
        if s: return s
    return None
Y=df.values.astype(float)
if np.nanmax(Y)>50: Y=np.log2(np.clip(Y,1e-6,None))
medb=np.median(Y[:,grp=="POAF"].mean(1)-Y[:,grp=="SR"].mean(1))
Y=quantile_normalize(Y); meda=np.median(Y[:,grp=="POAF"].mean(1)-Y[:,grp=="SR"].mean(1))
print(f"genome-wide median log2FC(POAF-SR): before QN={medb:+.3f} after QN={meda:+.3f}")

# OLS: expr ~ POAF, genome-wide; then map probes->genes and subset targets
X=np.column_stack([np.ones(len(grp)),(grp=="POAF").astype(float)]); n,k=X.shape
XtXi=np.linalg.pinv(X.T@X); B=(XtXi@X.T)@Y.T; resid=Y.T-X@B; dof=n-k
sig2=(resid**2).sum(0)/dof; se=np.sqrt(sig2*XtXi[1,1]); beta=B[1]; t=beta/se
p=2*stats.t.sf(np.abs(t),dof); fdr=bh(np.nan_to_num(p,nan=1.0))
res=pd.DataFrame({"rid":df.index.values,"log2FC":beta,"p":p,"fdr":fdr,"meanexpr":Y.mean(1)})
res["gene"]=res["rid"].map(rid_to_gene); res=res.dropna(subset=["gene"])
res=res.sort_values("meanexpr",ascending=False).drop_duplicates("gene").set_index("gene")
rows=[]
for g in TARGETS:
    if g in res.index:
        r=res.loc[g]; rows.append({"gene":g,"log2FC":round(r.log2FC,3),"p":f"{r.p:.3e}",
                                   "FDR":f"{r.fdr:.3e}","direction":"UP in POAF" if r.log2FC>0 else "DOWN in POAF"})
    else: rows.append({"gene":g,"log2FC":np.nan,"p":"no-probe","FDR":"no-probe","direction":"-"})
out=pd.DataFrame(rows); out.to_csv(os.path.join(os.path.dirname(__file__),"poaf_inflammation_DE.csv"),index=False)
pd.set_option("display.width",160)
print("\n===== GSE62871  POAF vs SR (pre-operative right atrium, diabetic) =====")
print(out.to_string(index=False))
print("\n[saved] poaf_inflammation_DE.csv")
