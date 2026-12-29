"""Patient-level coexpression using tumor lineage pseudobulk summaries."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from scipy.stats import rankdata
if len(sys.argv)!=2:
    raise SystemExit("Usage: python cellular.py <private_pseudobulk_directory>")
base=Path(sys.argv[1])
members=pd.read_csv("data_transcripts.tsv",sep="\t")
shared=members.loc[members.use=="included","gene"].tolist()
if len(shared)!=20: raise ValueError("Unexpected transcript definition")
target=["CYP2C8","CYP3A5","FMO4"]
hep="ALB ASGR1 TAT ARG1 CPS1 APOB".split()
entries={}
for series in ("GSE151530","GSE149614","GSE156625"):
    f=pd.read_csv(base/(series+".tsv"),sep="\t")
    assert not f.id.duplicated().any()
    for n in [10,50]:
        entries[(series,n)]=f.loc[f.cells>=n].copy()
def score(d,g):
 v=d[g];return ((v-v.mean())/v.std()).mean(axis=1).values
def bh(p):
 x=np.asarray(p);o=x.argsort();r=np.ones(len(x));r[o]=np.minimum(1.,np.minimum.accumulate((12*x[o]/np.arange(1,len(x)+1))[::-1])[::-1]);return r
def calc(x,y,adj):
 n=len(x)
 H=np.eye(n)-1/n
 if adj is not None:
    v=rankdata(adj);v-=v.mean();H-=np.outer(v,v)/(v@v)
 a=H@rankdata(x);z=H@rankdata(y)
 a/=np.linalg.norm(a);z/=np.linalg.norm(z)
 rng=np.random.default_rng(20261228)
 r=a@z; cnt=0; B=199999
 for t in range(0,B,2000):
    pr=rng.random((min(B-t,2000),n)).argsort(axis=1);v=z[pr]@H
    sim=v@a/np.linalg.norm(v,axis=1)
    cnt+=np.sum(abs(sim)>=abs(r)-1e-12)
 return r,(cnt+1)/(B+1)
results=[]
for key,w in entries.items():
 gs,n=key
 if len(w)<8 or not all(w[g].notna().all() and w[g].std()>0 for g in target):continue
 x=score(w,target);y=score(w,shared)
 for adj in [False,True]:
    if adj and not all(w[g].notna().all() for g in hep):continue
    ident=w[hep].mean(axis=1) if adj else None
    r,p=calc(x,y,ident)
    results.append(dict(series=gs,minimum=n,adjusted=adj,n=len(x),cells=w.cells.sum(),multi_sample=(w.samples>1).sum(),n_genes=len(shared),rho=r,p=p))
z=pd.DataFrame(results);z['q12']=bh(z.p)
print(z.to_csv(sep='\t',index=False),end='')
