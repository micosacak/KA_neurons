import numpy as np, pandas as pd, scanpy as sc
A=sc.read('early.h5ad'); E=A[A.obs.hpf<=24].copy()
GL=['olig2','nkx2.2a','nkx2.2b','nkx2.9','foxa2','gata3','gata2a','tal1','tal2','vsx1','vsx2','sim1a','pkd2l1','sst1.1','urp1','sox2','elavl3','id4','sox1a','her6','mnx1','isl1','neurod4','gad1b']
GL=[g for g in GL if g in E.var_names]
P={g:np.asarray(E[:,g].X.todense()).ravel()>0 for g in GL}
lfp=P['nkx2.2a']|P['nkx2.2b']|P['nkx2.9']|P['foxa2']
ka_tf=P['gata3']|P['gata2a']|P['tal1']|P['tal2']
nonV2=~(P['vsx1']|P['vsx2'])
cand2=lfp&ka_tf&nonV2&~P['olig2']
cand1=P['olig2']&ka_tf&nonV2&~lfp
KA=(E.obs.cluster=='glia.30').values
show=[g for g in ['gata3','gata2a','tal1','tal2','id4','sox1a','her6','pkd2l1','gad1b','sst1.1','urp1','sox2','elavl3','mnx1','neurod4'] if g in P]
for name,m in [("KA'' lineage (LFP marker + KA TF)",cand2),("KA' lineage (olig2 + KA TF, no LFP marker)",cand1)]:
    print(name,'n=',m.sum(),' of which in KA cluster:',(m&KA).sum())
    print('  by hpf:',pd.Series(E.obs.hpf[m].values).value_counts().sort_index().to_dict())
    print('  by cluster:',pd.Series(E.obs.cluster[m].values).value_counts().head(6).to_dict())
    print('  %:',{g:round(100*P[g][m].mean()) for g in show})
E.obs['lineage']=np.where(cand2,"KA''-lineage",np.where(cand1,"KA'-lineage",'other'))
E.write('early_le24.h5ad')
