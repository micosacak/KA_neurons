import scanpy as sc, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore")
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import spearmanr, mannwhitneyu
K=sc.read('dc_ka.h5ad'); K.obs['ka']=K.obs['sub'].map({'0':"KA'",'3':"KA'",'4':"KA'",'1':"KA''",'2':"KA''"})
K=K[K.obs.ka.notna()].copy()
K.obs['bin']=pd.cut(K.obs.hpf,[0,34,58,200],labels=['14-34 hpf','36-58 hpf','60-120 hpf']).astype(str)
print(pd.crosstab(K.obs.bin,K.obs.ka))
C=K.layers['counts']; grp=K.obs.bin+'|'+K.obs.ka
PB=pd.DataFrame({g:np.asarray(C[(grp==g).values].sum(0)).ravel() for g in grp.unique()},index=K.var_names).T
meta=pd.DataFrame({'bin':[i.split('|')[0].replace(' ','_').replace('-','_') for i in PB.index],'ka':['KA2' if i.endswith("''") else 'KA1' for i in PB.index]},index=PB.index)
pct=lambda k: np.asarray((C[(K.obs.ka==k).values]>0).mean(0)).ravel()
p1,p2=pct("KA'"),pct("KA''"); keep=(p1>=0.05)|(p2>=0.05)
dds=DeseqDataSet(counts=PB.loc[:,keep].astype(int),metadata=meta,design="~bin + ka",quiet=True); dds.deseq2()
st=DeseqStats(dds,contrast=['ka','KA2','KA1'],quiet=True); st.summary(); R=st.results_df
R['pct_KA1']=(100*p1[keep]).round(1); R['pct_KA2']=(100*p2[keep]).round(1)
R.to_csv('daniocell_pseudobulk.csv')
S=pd.read_csv('pub/pseudobulk_DE_all_genes.csv',index_col=0)
key=['gata3','sox1a','sox1b','gata2a','tal1','tal2','nkx6.1','foxa2','nkx2.2a','nkx2.2b','sox13','foxp2','sox5','myca','arid3a','id4','id2b','hes6','her6','zbtb16b','smad1','tcf21','gad1b','gad2','slc32a1','pkd2l1','pkd1l2a','sst1.1','urp1','urp2']
rows=[]
for g in key:
    if g in R.index and g in S.index:
        rows.append(dict(gene=g,sox1a_log2FC=round(S.loc[g,'log2FoldChange'],2),sox1a_padj=f"{S.loc[g,'padj']:.1e}",daniocell_log2FC=round(R.loc[g,'log2FoldChange'],2),daniocell_padj=f"{R.loc[g,'padj']:.1e}",dc_pct_KA1=R.loc[g,'pct_KA1'],dc_pct_KA2=R.loc[g,'pct_KA2']))
T=pd.DataFrame(rows); pd.set_option('display.width',250); print(T.to_string(index=False)); T.to_csv('replication_key_genes.csv',index=False)
# concordance over TFs significant in sox1a data
sig=S[(S.TF)&(S.padj<0.05)&(S.log2FoldChange.abs()>1)].index.intersection(R.index)
a=S.loc[sig,'log2FoldChange']; b=R.loc[sig,'log2FoldChange']
print('TFs sig in sox1a & tested in Daniocell:',len(sig),' same direction:',int((np.sign(a)==np.sign(b)).sum()),' spearman:',round(spearmanr(a,b).correlation,2))
sigb=R.loc[sig]; print(' of these sig (padj<0.05) in Daniocell same direction:',int(((sigb.padj<0.05)&(np.sign(sigb.log2FoldChange)==np.sign(a))).sum()))
allg=S.index.intersection(R.index); print('all genes spearman:',round(spearmanr(S.loc[allg,'log2FoldChange'],R.loc[allg,'log2FoldChange'],nan_policy='omit').correlation,2), len(allg))
K.write('dc_ka_labeled.h5ad')
