#!/usr/bin/env python3
"""H2b: accessibility at located site vs B' for E2 (|dPSI|). Frozen in ../H2B_FREEZE.md."""
import os
for n in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[n]="1"
import csv, sys
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
import RNA
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from a1_check import IndexedFasta, reverse_complement
FASTA=Path("/home/dashii/orcd/scratch/feng/gencode/v50/GRCh38.primary_assembly.genome.fa")
def rd(p): return list(csv.DictReader(open(p,newline=""),delimiter="\t"))
feats, events, s1 = rd(HERE/"h2_features.tsv"), rd(HERE/"s4_events.tsv"), {r["sbo_id"]:r for r in rd(HERE/"s1_comparisons.tsv")}
def idx(rs):
    seen=Counter(); out={}
    for r in rs:
        k=r["comparison_id"]; out[(k,seen[k])]=r; seen[k]+=1
    return out
fi,ei=idx(feats),idx(events); assert set(fi)==set(ei)
genome=IndexedFasta(FASTA)
def fetch(chrom,s1b,e1b,strand):
    seq=genome.fetch0(chrom,s1b-1,e1b) if hasattr(genome,"fetch0") else None
    if seq is None: return None
    return reverse_complement(seq) if strand=="-" else seq
rows=[]; abst=Counter(); diag=Counter()
for key in fi:
    f,e=fi[key],ei[key]
    body=e["exon_body_edit_distance"].strip()
    if body=="background": abst["background_no_site"]+=1; continue
    if f["rnaplex_dG"] in ("","NA") or f["rnacofold_dG"] in ("","NA"): abst["missing_dG"]+=1; continue
    chrom,s,t,strand=f["chrom"],int(f["start"]),int(f["end"]),f["strand"]
    L=100
    cs=max(1,s-L); ce=t+L
    # fetch in genomic orientation then orient
    g=genome.fetch0(chrom,cs-1,ce)
    if g is None: abst["fetch_fail"]+=1; continue
    up_g,ex_g,dn_g=g[:s-cs],g[s-cs:t-cs+1],g[t-cs+1:]
    if strand=="-":
        full=reverse_complement(g); ex=reverse_complement(ex_g); pre=len(reverse_complement(dn_g))
    else:
        full=g; ex=ex_g; pre=len(up_g)
    sbo=s1[f["sbo_id"]]["sbo_sequence"].upper().replace("U","T"); tgt=reverse_complement(sbo); n=len(tgt)
    if len(ex)<n: abst["exon_shorter"]+=1; continue
    best=(10**9,None)
    for i in range(len(ex)-n+1):
        h=sum(a!=b for a,b in zip(ex[i:i+n],tgt))
        if h<best[0]: best=(h,i)
    if best[0]>8: abst["hamming_gt8"]+=1; continue
    diag["hamming_eq_S4" if best[0]==int(body) else "hamming_ne_S4"]+=1
    if "N" in full: diag["fold_window_has_N"]+=1
    up=RNA.pfl_fold_up(full.replace("N","A"),1,80,40)
    # up[i][1] = prob nt i (1-based) unpaired
    a=np.array([up[pre+best[1]+j+1][1] for j in range(n)])
    rows.append(dict(sbo=f["sbo_id"],y=abs(float(e["dpsi"])),dg1=float(f["rnaplex_dG"]),dg2=float(f["rnacofold_dG"]),
                     am=a.mean(),an=a.min(),edit=float(body),ham=best[0],flip=f["strand_flip"]))
print("rows",len(rows),dict(abst),dict(diag))
g=np.array([r["sbo"] for r in rows],object); y=np.array([r["y"] for r in rows])
XB=np.array([[r["dg1"],r["dg2"]] for r in rows]); XF=np.c_[XB,[r["am"] for r in rows],[r["an"] for r in rows]]
XA=np.array([[r["edit"]] for r in rows])
print("SBOs",len(set(g)),"max share",max(Counter(g).values())/len(g))
def ridge(xtr,ytr,xte,alpha=1.0):
    mu,sd=xtr.mean(0),xtr.std(0); sd[sd==0]=1; a=(xtr-mu)/sd; b=(xte-mu)/sd; m=ytr.mean()
    w=np.linalg.solve(a.T@a+alpha*np.eye(a.shape[1]),a.T@(ytr-m)); return m+b@w
def oof(x,mask=None):
    mask=np.ones(len(y),bool) if mask is None else mask
    u=np.array(sorted(set(g[mask])),object); out=np.full((len(y),20),np.nan)
    for c,seed in enumerate(range(1,21)):
        sh=u.copy(); np.random.default_rng(seed).shuffle(sh)
        for held in np.array_split(sh,10):
            te=mask&np.isin(g,held); tr=mask&~te; out[te,c]=ridge(x[tr],y[tr],x[te])
    return np.nanmean(out,1)
def wsp(yv,p,w):
    ry,rp=rankdata(yv),rankdata(p); w=w/w.sum()
    my,mp=(w*ry).sum(),(w*rp).sum()
    return (w*(ry-my)*(rp-mp)).sum()/np.sqrt((w*(ry-my)**2).sum()*(w*(rp-mp)**2).sum())
def sw(gr,mult=None):
    c=Counter(gr); m={k:1 for k in c} if mult is None else mult
    return np.array([m[k]/c[k] for k in gr],float)
pB,pF,pA=oof(XB),oof(XF),oof(XA)
def delta(mask,pb,pf,mult=None):
    gg=g[mask]; w=sw(gg,mult); return wsp(y[mask],pf[mask],w)-wsp(y[mask],pb[mask],w)
allm=np.ones(len(y),bool)
d=delta(allm,pB,pF)
def boot(mask,pb,pf,n=2000,seed=1):
    idx=np.where(mask)[0]; gg=g[idx]; u=np.array(sorted(set(gg)),object)
    rows_of={k:idx[gg==k] for k in u}; rng=np.random.default_rng(seed); v=[]
    for _ in range(n):
        pick=rng.choice(u,len(u),replace=True)
        ii=np.concatenate([rows_of[k] for k in pick])
        w=np.concatenate([np.full(len(rows_of[k]),1.0/len(rows_of[k])) for k in pick])
        v.append(wsp(y[ii],pf[ii],w)-wsp(y[ii],pb[ii],w))
    return np.nanpercentile(v,[2.5,97.5])
out=[]
res={}
def rep(name,mask):
    pb=pB if mask.all() else oof(XB,mask); pf=pF if mask.all() else oof(XF,mask)
    pt=delta(mask,pb,pf); ci=boot(mask,pb,pf); res[name]=(pt,ci,len(set(g[mask])))
    out.append(f"| {name} | {mask.sum()} | {len(set(g[mask]))} | {pt:+.4f} | [{ci[0]:+.4f}, {ci[1]:+.4f}] |")
rep("primary",allm)
rep("no-DG992",g!="DG992")
rng=np.random.default_rng(1); keep=np.zeros(len(y),bool)
for k in sorted(set(g)):
    ii=np.where(g==k)[0]; keep[rng.permutation(ii)[:10]]=True
rep("cap-10",keep)
loo=[]
for k in sorted(set(g)):
    m=g!=k; loo.append((delta(m,pB,pF),k))
loo.sort(key=lambda t:abs(t[0]-d),reverse=True)
w=sw(g)
pri,nod=res["primary"],res["no-DG992"]
if min(pri[2],nod[2])<40: VERDICT="Verdict (frozen criteria): ABANDON (<40 SBOs)."
elif pri[1][0]>0 and nod[1][0]>0: VERDICT="Verdict (frozen criteria): POSITIVE (exploratory)."
else: VERDICT="Verdict (frozen criteria): NEGATIVE (primary or no-DG992 CI lower bound <= 0)."
txt=["# H2b results (v2, after post-hoc Amendment A3; v1 superseded) (exploratory, post-negative; frozen H2B_FREEZE.md)","",
 f"rows {len(rows)}; abstained {dict(abst)}; Hamming vs S4 diagnostic {dict(diag)}; SBOs {len(set(g))}; strand flips {sum(r['flip']=='True' or r['flip']=='1' for r in rows)}",
 "","| analysis | n | SBOs | delta rho (F - B') | 95% CI |","|---|---|---|---|---|",*out,"",
 f"Descriptive weighted Spearman with |dPSI|: A (edit distance) {wsp(y,pA,w):+.4f}; B' {wsp(y,pB,w):+.4f}; F {wsp(y,pF,w):+.4f}. Unweighted: B' {np.corrcoef(rankdata(y),rankdata(pB))[0,1]:+.4f}, F {np.corrcoef(rankdata(y),rankdata(pF))[0,1]:+.4f}.",
 f"Leave-one-SBO-out: max |change in delta| {max(abs(a-d) for a,_ in loo):.4f} (SBO {loo[0][1]}).",
 "",VERDICT,"","Within-responder, range-restricted |dPSI|; rho attenuated. Not specificity or risk."]
(HERE/"H2B_RESULTS.md").write_text("\n".join(txt)+"\n"); print("\n".join(txt))
