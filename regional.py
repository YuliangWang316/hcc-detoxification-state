"""Within-patient P62 analysis on matched sectors. Run with a local authorized matrix."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
if len(sys.argv)!=2:
    raise SystemExit("Usage: python regional.py <matched_sector_matrix.tsv>")
names=['CYP2C8','CYP2A7','CYP27A1','CYP3A5','FMO4','Phase I','Phase II','Phase III']
d=pd.read_csv(Path(sys.argv[1]),sep='\t')
assert len(d)==54 and d.code.nunique()==18
cols=['P62']+names
d=d[d.groupby('code').P62.transform('size')>1].sort_values(['code','region'])
G=d.groupby('code')
assert len(d)==52 and d.code.nunique()==16 and not d[cols].isnull().values.any()
size=G.P62.transform('size').to_numpy()
x=(d[cols]-G[cols].transform('mean')).values
ix=[np.arange(len(d))[d.code.values==key] for key in sorted(d.code.unique())]
aux=d.Hepatic_identity-G.Hepatic_identity.transform('mean')
assert abs(np.corrcoef(aux,x[:,0])[0,1]-.49347874264264463)<1e-9
def calc(X):
    X=X/np.linalg.norm(X,axis=0)
    r=X[:,0]@X[:,1:]
    # 16 independent sampling blocks (retain all matched regions of a selected patient).
    B=199999;seed=20261228;rng=np.random.default_rng(seed)
    u=np.zeros_like(r)
    for it in range(0,B,4000):
        b=min(B-it,4000)
        vals=np.zeros((b,len(d)))
        for a in ix:
            order=rng.random((b,len(a))).argsort(axis=1)
            vals[:,a]=X[a,0][order]
        u+=(abs(vals@X[:,1:])>=abs(r)-1e-12).sum(axis=0)
    p=(u+1)/(B+1)
    XX=np.array([X[a].T@X[a] for a in ix])
    def get(A):
        A=A.sum(axis=1)
        return A[:,0,1:]/np.sqrt(A[:,0,0,None]*np.diagonal(A,axis1=1,axis2=2)[:,1:])
    boot=get(XX[rng.integers(0,16,(19999,16))])
    loo=get(XX[np.array([np.delete(np.arange(16),i) for i in range(16)])])
    return pd.DataFrame(dict(gene=names,n=16,sectors=52,r=r,p=p,q8=false_discovery_control(p),lo=np.quantile(boot,.025,axis=0),hi=np.quantile(boot,.975,axis=0),loo_min=loo.min(axis=0),loo_max=loo.max(axis=0),permutations=B))
a=pd.concat([calc(x).assign(design='centered'),calc(x/np.sqrt(size)[:,None]).assign(design='patient_scaled')])
a['q16']=false_discovery_control(a.p.to_numpy())
a.to_csv(sys.stdout,sep='\t',index=False,float_format='%.10g')
