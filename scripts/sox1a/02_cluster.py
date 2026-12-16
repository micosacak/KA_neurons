import scanpy as sc, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
A=sc.read('./all.h5ad')
A=A[(A.obs.n_genes_by_counts>400)&(A.obs.pct_counts_mt<10)].copy()
sc.pp.highly_variable_genes(A,n_top_genes=3000,batch_key='stage')
B=A[:,A.var.highly_variable].copy(); B.X=B.X.toarray() if hasattr(B.X,'toarray') else B.X; sc.pp.scale(B,max_value=10); sc.tl.pca(B,n_comps=40); A.obsm['X_pca']=B.obsm['X_pca']; del B
import scanpy.external as sce
sce.pp.harmony_integrate(A,'stage') if False else None
sc.pp.neighbors(A,n_pcs=30); sc.tl.umap(A); sc.tl.leiden(A,resolution=1.0,key_added='leiden')
g=['GFP','sox1a','sox2','her4.1','elavl3','pkd2l1','pkd1l2a','gata3','tal2','gata2a','urp1','urp2','sst1.1','olig2','nkx2.2a','nkx6.1','foxa2','gata3','vsx1','foxp2','slc6a5','slc17a6b','mnx1','tph2','hbbe1.1']
df=A[:,g].to_df()>0
t=df.groupby(A.obs.leiden).mean().round(2); t['n']=A.obs.leiden.value_counts()
pd.set_option('display.width',250); print(t)
A.write('./clust.h5ad')
