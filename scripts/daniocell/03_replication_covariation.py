import scanpy as sc, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore")
from sklearn.cluster import KMeans
from sklearn.decomposition import TruncatedSVD
K=sc.read('dc_ka_labeled.h5ad'); X=K.X.tocsr(); genes=list(K.var_names)
pairs=[('her6','sox1b'),('skib','gata3'),('zfpm1','gata3'),('her6','gata3'),('id4','tal1'),('id4','gata2a'),('id2b','nkx6.1'),('hes6','tal1')]
G=sorted(set(sum(map(list,pairs),[]))); G=[g for g in G if g in genes]; gi=[genes.index(g) for g in G]
ka=K.obs.ka.values; b=K.obs.bin.values; bins=sorted(set(b))
hv=np.where(np.asarray((X>0).mean(0)).ravel()>0.1)[0]; Z0=TruncatedSVD(20,random_state=0).fit_transform(X[:,hv])
def corr(idx,seed,size=3):
    M=[]
    for s in bins:
        ii=idx[b[idx]==s]
        if len(ii)<6: continue
        n=max(2,len(ii)//size); lab=KMeans(n,random_state=seed,n_init=2).fit_predict(Z0[ii])
        mm=np.vstack([np.asarray(X[ii[lab==c]][:,gi].mean(0)).ravel() for c in np.unique(lab)]); M.append(mm-mm.mean(0))
    M=np.vstack(M); Z=(M-M.mean(0))/(M.std(0)+1e-9); C=Z.T@Z/len(Z)
    return {p:C[G.index(p[0]),G.index(p[1])] for p in pairs if p[0] in G and p[1] in G}, len(M)
rng=np.random.default_rng(2); out=[]
for k in ["KA'","KA''"]:
    idx=np.where(ka==k)[0]; _,nm=corr(idx,0); print(k,'metacells',nm)
    bs=[corr(np.concatenate([rng.choice(idx[b[idx]==s],int(0.8*(b[idx]==s).sum()),replace=False) for s in bins]),r)[0] for r in range(200)]
    for p in bs[0]:
        v=np.array([d[p] for d in bs]); out.append(dict(pair=f'{p[0]}~{p[1]}',ka=k,lo=np.percentile(v,2.5),med=np.median(v),hi=np.percentile(v,97.5),v=v))
D=pd.DataFrame(out); res=[]
for p in D.pair.unique():
    a=D[(D.pair==p)&(D.ka=="KA'")].iloc[0]; c=D[(D.pair==p)&(D.ka=="KA''")].iloc[0]; diff=a.v-c.v
    res.append(dict(pair=p,KA1=f'{a.med:.2f} [{a.lo:.2f},{a.hi:.2f}]',KA2=f'{c.med:.2f} [{c.lo:.2f},{c.hi:.2f}]',p_diff=round(2*min((diff<=0).mean(),(diff>=0).mean()),3)))
R=pd.DataFrame(res); print(R.to_string(index=False)); R.to_csv('daniocell_covariation.csv',index=False)
