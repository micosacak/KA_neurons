import scanpy as sc, anndata as ad, numpy as np, pandas as pd, glob, sys, warnings
warnings.filterwarnings("ignore")
ads=[]
# usage: python3 01_load_qc.py <folder containing the four *dpf_filtered_feature_bc_matrix folders>
DATA=sys.argv[1] if len(sys.argv)>1 else 'data'
for d in sorted(glob.glob(DATA+'/**/*dpf_filtered_feature_bc_matrix',recursive=True)):
    st=d.split('/')[-1].split('_')[0]
    a=sc.read_10x_mtx(d,var_names='gene_symbols',make_unique=True)
    a.obs['stage']=st; a.obs_names=[st+'_'+b for b in a.obs_names]; ads.append(a)
A=ad.concat(ads,join='outer'); A.var_names_make_unique()
A.var['mt']=A.var_names.str.startswith('mt-')
sc.pp.calculate_qc_metrics(A,qc_vars=['mt'],inplace=True,percent_top=None,log1p=False)
print(A.obs.groupby('stage')[['n_genes_by_counts','total_counts','pct_counts_mt']].median())
A.layers['counts']=A.X.copy()
sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
X=A[:,['GFP','vsx1','sox1a','pkd2l1','gata3','tal2','tal1','gata2a','urp1','urp2','sst1.1','olig2','nkx2.2a','nkx6.1','foxa2','nkx2.9','gata2b','pkd1l2a','vsx2','elavl3','sox2']].to_df()>0
print(X.groupby(A.obs.stage).mean().T.round(3))
A.write('./all.h5ad')
