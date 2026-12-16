import scanpy as sc, pandas as pd, numpy as np, scipy.sparse as sp, os, warnings; warnings.filterwarnings("ignore")
# With KA_cells_used_in_paper.csv in the working folder the cell list is already doublet-free and scrublet is not needed.
PAPER_LIST = os.path.exists("KA_cells_used_in_paper.csv")
A=sc.read('all.h5ad'); C=sc.read('clust.h5ad'); K=sc.read('ka.h5ad')
# doublets per sample on raw counts (scrublet 0.2.3; installs on Python <= 3.11)
dbl=pd.Series(False,index=A.obs_names); sc_=pd.Series(np.nan,index=A.obs_names)
if not PAPER_LIST:
    import scrublet as scr
    for s in A.obs.stage.unique():
        m=(A.obs.stage==s).values; X=A.layers['counts'][m]
        S=scr.Scrublet(X,expected_doublet_rate=0.06,random_state=0); d,p=S.scrub_doublets(verbose=False)
        if p is None: p=d>np.quantile(d,0.94)
        dbl[m]=p; sc_[m]=d
K.obs['doublet']=dbl.loc[K.obs_names].values; K.obs['doublet_score']=sc_.loc[K.obs_names].values
print('doublet rate all:',dbl.loc[C.obs_names].mean().round(3),' KA:',K.obs.doublet.mean().round(3))
print(K.obs.groupby(['ka'])['doublet'].mean().round(3))
# hb ambient
hb=[g for g in A.var_names if g.startswith(('hbb','hba','hbe','hbaa','hbba','hbbe','hbae'))]
cnt=A[K.obs_names].layers['counts']; tot=np.asarray(cnt.sum(1)).ravel(); hbc=np.asarray(cnt[:,[list(A.var_names).index(g) for g in hb]].sum(1)).ravel()
K.obs['pct_hb']=100*hbc/tot
print('hb genes',len(hb),' median %hb reads in KA:',K.obs.groupby('ka').pct_hb.median().round(3).to_dict(), ' 95th:',np.percentile(K.obs.pct_hb,95).round(2))
# QC per subtype
K.obs['total_counts']=A.obs.loc[K.obs_names,'total_counts'].values; K.obs['n_genes']=A.obs.loc[K.obs_names,'n_genes_by_counts'].values; K.obs['pct_mt']=A.obs.loc[K.obs_names,'pct_counts_mt'].values
print(K.obs.groupby(['stage','ka'])[['total_counts','n_genes','pct_mt']].median().round(1))
K.layers['counts']=A[K.obs_names].layers['counts']
if PAPER_LIST: K.obs['doublet']=False   # paper cell list is already doublet-free
Kc=K[~K.obs.doublet].copy(); print('KA after doublet removal:',Kc.n_obs, Kc.obs.groupby(['stage','ka']).size().to_dict())
os.makedirs('pub', exist_ok=True); Kc.write('pub/ka_clean.h5ad')
