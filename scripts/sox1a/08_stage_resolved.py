import scanpy as sc, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
K=sc.read('pub/ka_clean.h5ad'); X=K.X.tocsr(); genes=list(K.var_names)
st=['1dpf','2dpf','3dpf','5dpf']; ka=K.obs.ka.values; stage=K.obs.stage.values
mat=['gad1b','gad2','slc32a1','pkd2l1','pkd1l2a','sv2a','snap25a','sst1.1','urp1','id4','id2b','tal1','gata2a','sox2']
rows=[]
for s in st:
    for k in ["KA'","KA''"]:
        m=(stage==s)&(ka==k)
        r={'stage':s,'subtype':k,'n_cells':int(m.sum())}
        for g in mat: r['%'+g]=round(100*float((X[m][:,genes.index(g)]>0).mean()),1)
        rows.append(r)
P=pd.DataFrame(rows); print(P.to_string(index=False))
# per-stage covariation with subsampling
pairs=[('id4','tal1'),('id4','gata2a')]; G=['id4','tal1','gata2a']; gi=[genes.index(g) for g in G]
Z0=TruncatedSVD(30,random_state=0).fit_transform(X[:,np.where(np.asarray((X>0).mean(0)).ravel()>0.1)[0]])
def corr(ii,seed):
    n=max(4,len(ii)//5); lab=MiniBatchKMeans(n,random_state=seed,n_init=1,batch_size=256).fit_predict(Z0[ii])
    M=np.vstack([np.asarray(X[ii[lab==c]][:,gi].mean(0)).ravel() for c in np.unique(lab)])
    C=np.corrcoef(M.T); return C[0,1],C[0,2]
rng=np.random.default_rng(3); out=[]
for s in st:
    V={}
    for k in ["KA'","KA''"]:
        idx=np.where((stage==s)&(ka==k))[0]
        V[k]=np.array([corr(rng.choice(idx,int(0.8*len(idx)),replace=False),b) for b in range(200)])
    for j,(a,b) in enumerate(pairs):
        d=V["KA'"][:,j]-V["KA''"][:,j]
        out.append(dict(stage=s,pair=f'{a}~{b}',
            KA1_median=round(np.nanmedian(V["KA'"][:,j]),2),KA1_lo=round(np.nanpercentile(V["KA'"][:,j],2.5),2),KA1_hi=round(np.nanpercentile(V["KA'"][:,j],97.5),2),
            KA2_median=round(np.nanmedian(V["KA''"][:,j]),2),KA2_lo=round(np.nanpercentile(V["KA''"][:,j],2.5),2),KA2_hi=round(np.nanpercentile(V["KA''"][:,j],97.5),2),
            p_diff=round(2*min((d<=0).mean(),(d>=0).mean()),3)))
C=pd.DataFrame(out); print(C.to_string(index=False))
P.to_csv('pub/stage_markers.csv',index=False); C.to_csv('pub/stage_covariation.csv',index=False)
