import scanpy as sc, pandas as pd, numpy as np, re, warnings; warnings.filterwarnings("ignore")
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
K=sc.read('pub/ka_clean.h5ad')
C=K.layers['counts']; groups=K.obs.stage.astype(str)+'|'+K.obs.ka.astype(str)
PB=pd.DataFrame({g:np.asarray(C[(groups==g).values].sum(0)).ravel() for g in groups.unique()},index=K.var_names).T
meta=pd.DataFrame({'stage':[i.split('|')[0] for i in PB.index],'ka':['KA2' if i.endswith("''") else 'KA1' for i in PB.index]},index=PB.index)
pct=lambda k: np.asarray((C[(K.obs.ka==k).values]>0).mean(0)).ravel()
p1,p2=pct("KA'"),pct("KA''")
keep=((p1>=0.05)|(p2>=0.05)) & ~K.var_names.str.match(r'^(hb[ab]|hbe|mt-)')
PB=PB.loc[:,keep]
dds=DeseqDataSet(counts=PB.astype(int),metadata=meta,design="~stage + ka",quiet=True); dds.deseq2()
st=DeseqStats(dds,contrast=['ka','KA2','KA1'],quiet=True); st.summary(); R=st.results_df
R['pct_KA1']=(100*p1[keep]).round(1); R['pct_KA2']=(100*p2[keep]).round(1); R['TF']=K.var.tf[keep].values
nonTF={'mylka','nuak1b','prdx5','arg2','rps4x','eif5a2','msi2b','hmgn3','INSM2','rab2a','rps10','ezrb','rpl35','rpl35a','eno1a','tpi1b','ran','UBB','ubb','eef1db','rbm8a','ywhaz','cycsb','rpl6','uqcrb','csnk2b','ube2v1','pkma','rab14','ncalda','stau2','hnrnpa0a','hnrnpa0b','hnrnpa1b','fez1','ppp1r10','gadd45ab','rbfox2','purab'}
R.loc[R.index.isin(nonTF),'TF']=False
R.to_csv('pub/pseudobulk_DE_all_genes.csv')
sig=R[(R.padj<0.05)&(R.log2FoldChange.abs()>1)]
print('sig genes:',len(sig),' up KA2:',(sig.log2FoldChange>0).sum(),' up KA1:',(sig.log2FoldChange<0).sum())
T=sig[sig.TF].sort_values('log2FoldChange',ascending=False)
pd.set_option('display.width',200); pd.set_option('display.max_rows',200)
print(T[['log2FoldChange','padj','pct_KA1','pct_KA2']].round(4).to_string())
T.to_csv('pub/pseudobulk_DE_TFs.csv')
for g in ['gata3','gata2a','tal1','tal2','sox1a','sox1b','nkx6.1','her6','id4','id2a','id2b','zfpm1','skib','ncor2','gad1b','gad2','slc32a1','pkd2l1','sst1.1','urp1','zbtb16b','nr2f1b','smad1','sall2']:
    if g in R.index: print(g, R.loc[g,['log2FoldChange','padj']].round(4).to_dict())
