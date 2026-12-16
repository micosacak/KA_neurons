import scanpy as sc, pandas as pd, numpy as np, re, warnings; warnings.filterwarnings("ignore")
A=sc.read('clust.h5ad')
# KA clusters are identified from marker genes, NOT from Leiden cluster numbers:
# Leiden numbering changes between computers and package versions.
# KA cluster = pkd2l1 detected in >=50% of cells (KA clusters: 74-100%; all other clusters: <=14%).
# KA'' = urp1 detected in more cells than sst1.1; otherwise KA'.
import os
frac=(A[:,['pkd2l1','sst1.1','urp1']].to_df()>0).groupby(A.obs.leiden).mean()
ka_cl=frac[frac.pkd2l1>=0.5]
m={c:("KA''" if r['urp1']>r['sst1.1'] else "KA'") for c,r in ka_cl.iterrows()}
print('KA clusters (marker-based):'); print(ka_cl.round(2).assign(subtype=pd.Series(m)))
K=A[A.obs.leiden.isin(list(m))].copy(); K.obs['ka']=K.obs.leiden.map(m).astype('category')
# Optional: use exactly the cells of the paper (barcodes from KA_cells_used_in_paper.csv)
if os.path.exists('KA_cells_used_in_paper.csv'):
    P=pd.read_csv('KA_cells_used_in_paper.csv',index_col=0)
    K=A[A.obs_names.isin(P.index)].copy(); K.obs['ka']=P.loc[K.obs_names,'KA_subtype'].map({'KA_prime':"KA'",'KA_double_prime':"KA''"}).astype('category')
    print('Using the',K.n_obs,'cells listed in KA_cells_used_in_paper.csv (doublets already removed)')
K=K[K.obs.stage!='3dpf_x'].copy()
print(pd.crosstab(K.obs.stage,K.obs.ka))
hs=set(open('hs_tfs.txt').read().split())
def tf(g):
    u=g.upper().replace('.','-')
    for c in [u, re.sub(r'[AB]$','',u), re.sub(r'(-\d+)?[AB]?$','',u), re.sub(r'L$','',re.sub(r'[AB]$','',u))]:
        if c in hs: return True
    return bool(re.match(r'^(her|hey|hes)\d',g))
K.var['tf']=[tf(g) for g in K.var_names]; print('TFs mapped:',K.var.tf.sum())
K.write('ka.h5ad')
res=[]
for st in ['1dpf','2dpf','3dpf','5dpf']:
    S=K[K.obs.stage==st].copy()
    sc.tl.rank_genes_groups(S,'ka',groups=["KA''"],reference="KA'",method='wilcoxon',pts=True)
    d=sc.get.rank_genes_groups_df(S,"KA''"); d['stage']=st
    X=(S[:,d.names].X>0)
    import numpy as np
    d["pct_KA''"]=np.asarray(X[(S.obs.ka=="KA''").values].mean(0)).ravel(); d["pct_KA'"]=np.asarray(X[(S.obs.ka=="KA'").values].mean(0)).ravel()
    res.append(d)
R=pd.concat(res); R=R[R.names.isin(K.var_names[K.var.tf])]
R.to_csv('de_tf_long.csv',index=False)
W=R.pivot(index='names',columns='stage',values='logfoldchanges')
P=R.pivot(index='names',columns='stage',values='pvals_adj')
a=R.pivot(index='names',columns='stage',values="pct_KA''"); b=R.pivot(index='names',columns='stage',values="pct_KA'")
sig=((P<0.05)&(W.abs()>1)&((a>0.25)|(b>0.25)))
up=(sig&(W>0)).sum(1); dn=(sig&(W<0)).sum(1)
S=pd.DataFrame({'n_stages_KA2_up':up,'n_stages_KA1_up':dn,'meanLFC':W.mean(1)})
for st in W.columns: S['LFC_'+st]=W[st].round(2); S["pct2_"+st]=a[st].round(2); S["pct1_"+st]=b[st].round(2)
S.to_csv('tf_summary.csv')
pd.set_option('display.width',250); pd.set_option('display.max_rows',200); pd.set_option('display.max_columns',30)
c=[c for c in S.columns if c.startswith(('n_','mean','LFC'))]
print("KA'' enriched"); print(S[S.n_stages_KA2_up>=2].sort_values(['n_stages_KA2_up','meanLFC'],ascending=False)[c].round(2))
print("KA' enriched"); print(S[S.n_stages_KA1_up>=2].sort_values(['n_stages_KA1_up','meanLFC'],ascending=[False,True])[c].round(2))
