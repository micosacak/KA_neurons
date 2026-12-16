# Build early.h5ad from the output of 05_extract_early_spinal.py.
# Daniocell stores log-normalised values only; counts are recovered as expm1(value) * nCount_RNA / 1e4.
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
z=np.load('early_csc.npz'); meta=pd.read_csv('early_meta.csv',index_col=0)
genes=[l.strip() for l in open('dc_genes.txt')]
X=sp.csc_matrix((z['data'],z['indices'],z['indptr']),shape=tuple(z['shape'])).T.tocsr()  # cells x genes
cnt=X.copy(); cnt.data=np.expm1(cnt.data)
cnt=sp.diags(meta['nCount_RNA'].values/1e4)@cnt; cnt.data=np.round(cnt.data)
A=ad.AnnData(X=X,obs=meta,var=pd.DataFrame(index=genes)); A.layers['counts']=cnt.tocsr()
A.write('early.h5ad'); print(A)
