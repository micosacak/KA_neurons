# Fig. S5 of the revised manuscript (Fig. S1 of the first submission): Daniocell replication.
import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.gridspec as gs, warnings; warnings.filterwarnings("ignore")
from adjustText import adjust_text
from scipy.stats import spearmanr
plt.rcParams.update({'font.family':['Liberation Sans','DejaVu Sans'],'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
C1,C2='#3B6FB6','#D1495B'
K=sc.read('dc_ka.h5ad'); lab=K.obs['sub'].map({'0':"KA'",'3':"KA'",'4':"KA'",'1':"KA''",'2':"KA''"})
U=K.obsm['X_umap']; R=pd.read_csv('daniocell_pseudobulk.csv',index_col=0); S=pd.read_csv('pub/pseudobulk_DE_all_genes.csv',index_col=0)
L=sc.read('dc_ka_labeled.h5ad')
def L_(ax,t): ax.text(-0.12,1.04,t,transform=ax.transAxes,fontsize=12,fontweight='bold')
fig=plt.figure(figsize=(7.2,7.4)); G=gs.GridSpec(2,2,figure=fig,hspace=0.45,wspace=0.35)
ax=fig.add_subplot(G[0,0]); L_(ax,'A')
m1=(lab=="KA'").values; m2=(lab=="KA''").values; m0=lab.isna().values
ax.scatter(U[m0,0],U[m0,1],s=6,c='lightgrey',lw=0,label=f'unassigned (n={m0.sum()})'); ax.scatter(U[m1,0],U[m1,1],s=6,c=C1,lw=0,label=f'KA′ (n={m1.sum()})'); ax.scatter(U[m2,0],U[m2,1],s=6,c=C2,lw=0,label=f'KA″ (n={m2.sum()})')
ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2');ax.legend(frameon=False,markerscale=2,fontsize=6.5,loc='best')
ax.set_title('Daniocell KA cluster (16–120 hpf)',fontsize=8)
ax=fig.add_subplot(G[0,1]); L_(ax,'B')
sig=S[(S.TF)&(S.padj<0.05)&(S.log2FoldChange.abs()>1)].index.intersection(R.index)
a=S.loc[sig,'log2FoldChange']; b=R.loc[sig,'log2FoldChange'].clip(-12,12)
col=[C2 if v>0 else C1 for v in a]; ax.scatter(a,b,s=10,c=col,lw=0)
ax.axhline(0,c='grey',lw=0.5); ax.axvline(0,c='grey',lw=0.5)
txt=[ax.text(a[g],b[g],g,fontsize=6,style='italic') for g in ['foxa2','nkx2.2a','nkx2.2b','foxp2','gata3','sox1a','her6','zbtb16b','smad1','sox13','myca','id4'] if g in sig]
adjust_text(txt,ax=ax,arrowprops=dict(arrowstyle='-',lw=0.3,color='grey'))
r=spearmanr(a,b).correlation; same=int((np.sign(a)==np.sign(R.loc[sig,'log2FoldChange'])).sum())
ax.set_xlabel(r'log2 FC KA″/KA′, $\mathit{sox1a{:}eGFP}$ data'); ax.set_ylabel('log2 FC KA″/KA′, Daniocell')
ax.set_title(f'{len(sig)} TFs different in $\\mathit{{sox1a{{:}}eGFP}}$ data\n{same}/{len(sig)} same direction, Spearman r = {r:.2f}',fontsize=8)
ax=fig.add_subplot(G[1,:]); L_(ax,'C')
genes=['gad1b','gad2','slc32a1','pkd2l1','sst1.1','urp1','gata2a','gata3','tal1','tal2','sox1a','sox1b','foxa2','nkx2.2a','nkx2.2b','foxp2','id4','id2b','hes6','her6','smad1','zbtb16b']
grp=[("KA'",s) for s in ['14-34 hpf','36-58 hpf','60-120 hpf']]+[("KA''",s) for s in ['14-34 hpf','36-58 hpf','60-120 hpf']]
P=np.zeros((len(grp),len(genes))); M=np.zeros_like(P)
for i,(k,s) in enumerate(grp):
    m=((L.obs.ka==k)&(L.obs.bin==s)).values
    for j,g in enumerate(genes):
        x=np.asarray(L[m,g].X.todense()).ravel(); P[i,j]=(x>0).mean(); M[i,j]=x.mean()
Ms=M/(M.max(0,keepdims=True)+1e-9)
for i in range(len(grp)): ax.scatter(range(len(genes)),[i]*len(genes),s=P[i]*60,c=Ms[i],cmap='Reds',vmin=0,vmax=1,edgecolors='grey',linewidths=0.3)
ax.set_xticks(range(len(genes)),genes,rotation=90,style='italic'); ax.set_yticks(range(len(grp)),[('KA′ ' if k=="KA'" else 'KA″ ')+s.replace('14-34','18-34').replace('-','–') for k,s in grp])
ax.set_xlim(-0.6,len(genes)-0.4); ax.set_ylim(len(grp)-0.5,-0.5); ax.spines[:].set_visible(False); ax.tick_params(length=0)
for x in (3.5,5.5,11.5): ax.axvline(x,c='grey',lw=0.5,ls='--')
fig.savefig('FigureS5.png',dpi=600,bbox_inches='tight'); fig.savefig('FigureS5.pdf',bbox_inches='tight')
