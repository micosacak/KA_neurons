import scanpy as sc, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore")
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
K=sc.read('pub/ka_clean.h5ad'); X=K.X.tocsr(); genes=list(K.var_names)
pairs=[('her6','sox1b'),('her6','gata3'),('her6','sox1a'),('her6','nkx6.1'),('zfpm1','gata3'),('skib','gata3'),('ncor2','gata3'),
       ('id4','tal1'),('id4','gata2a'),('id2a','gata2a'),('id2b','nkx6.1'),('id2b','tal2'),('id1','tal1'),('hes6','tal1')]
G=sorted(set(sum(map(list,pairs),[]))); gi=[genes.index(g) for g in G]
ka=K.obs.ka.values; stage=K.obs.stage.values; st=['1dpf','2dpf','3dpf','5dpf']
pct=np.asarray((X>0).mean(0)).ravel(); hv=np.where(pct>0.1)[0]
Z0=TruncatedSVD(30,random_state=0).fit_transform(X[:,hv])
def corr(idx,seed):
    M=[]
    for s in st:
        ii=idx[stage[idx]==s]; n=max(3,len(ii)//5)
        lab=MiniBatchKMeans(n,random_state=seed,n_init=1,batch_size=256).fit_predict(Z0[ii])
        mm=np.vstack([np.asarray(X[ii[lab==c]][:,gi].mean(0)).ravel() for c in np.unique(lab)])
        M.append(mm-mm.mean(0))
    M=np.vstack(M); Z=(M-M.mean(0))/(M.std(0)+1e-9); C=Z.T@Z/len(Z)
    return {p:C[G.index(p[0]),G.index(p[1])] for p in pairs}
rng=np.random.default_rng(1); B=200; out=[]
for k in ["KA'","KA''"]:
    idx=np.where(ka==k)[0]; est=corr(idx,0)
    boots=[]
    for b in range(B):
        bi=np.concatenate([rng.choice(idx[stage[idx]==s],int(0.8*(stage[idx]==s).sum()),replace=False) for s in st])
        boots.append(corr(bi,b))
    for p in pairs:
        v=np.array([d[p] for d in boots])
        out.append(dict(pair=f'{p[0]}~{p[1]}',subtype=k,r=est[p],lo=np.percentile(v,2.5),hi=np.percentile(v,97.5),boot=v))
D=pd.DataFrame(out)
res=[]
for p in D.pair.unique():
    a=D[(D.pair==p)&(D.subtype=="KA'")].iloc[0]; b=D[(D.pair==p)&(D.subtype=="KA''")].iloc[0]
    diff=a.boot-b.boot
    res.append(dict(pair=p,r_KA1=round(a.r,2),CI_KA1=f'[{a.lo:.2f}, {a.hi:.2f}]',r_KA2=round(b.r,2),CI_KA2=f'[{b.lo:.2f}, {b.hi:.2f}]',
        diff=round(a.r-b.r,2),CI_diff=f'[{np.percentile(diff,2.5):.2f}, {np.percentile(diff,97.5):.2f}]',
        p_boot=round(2*min((diff<=0).mean(),(diff>=0).mean()),3)))
R=pd.DataFrame(res); R.to_csv('pub/covariation_subsample.csv',index=False); print(R.to_string(index=False))
D.drop(columns='boot').to_csv('pub/covariation_subsample_long.csv',index=False)
