import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.gridspec as gs, warnings; warnings.filterwarnings("ignore")
from adjustText import adjust_text
plt.rcParams.update({'font.family':['Liberation Sans','DejaVu Sans'],'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
C1,C2='#3B6FB6','#D1495B'
K=sc.read('pub/ka_clean_umap.h5ad'); K.obs['ka']=K.obs.ka.astype(str)
st=['1dpf','2dpf','3dpf','5dpf']; U=K.obsm['X_umap']; isA=(K.obs.ka=="KA'").values
PB=pd.read_csv('pub/pseudobulk_DE_all_genes.csv',index_col=0)
def lab(ax,t,x=-0.1): ax.text(x,1.04,t,transform=ax.transAxes,fontsize=12,fontweight='bold',va='bottom')
def expr(g): x=K[:,g].X; return np.asarray(x.todense()).ravel() if hasattr(x,'todense') else np.asarray(x).ravel()
def nice(k): return "KA′" if k=="KA'" else "KA″"
def dot(ax,genes,groups):
    P=np.zeros((len(groups),len(genes))); M=np.zeros_like(P)
    for i,(k,s) in enumerate(groups):
        m=(K.obs.ka==k).values & ((K.obs.stage==s).values if s else True)
        for j,g in enumerate(genes): x=expr(g)[m]; P[i,j]=(x>0).mean(); M[i,j]=x.mean()
    Ms=M/(M.max(0,keepdims=True)+1e-9)
    for i in range(len(groups)): ax.scatter(np.arange(len(genes)),[i]*len(genes),s=P[i]*60,c=Ms[i],cmap='Reds',vmin=0,vmax=1,edgecolors='grey',linewidths=0.3)
    ax.set_xticks(range(len(genes)),genes,rotation=90,style='italic'); ax.set_yticks(range(len(groups)),[nice(k)+(' '+s.replace('dpf',' dpf') if s else '') for k,s in groups])
    ax.set_xlim(-0.6,len(genes)-0.4); ax.set_ylim(len(groups)-0.5,-0.5); ax.spines[:].set_visible(False); ax.tick_params(length=0)
def dotlegend(fig,x,y):
    a=fig.add_axes([x,y,0.15,0.06]); a.axis('off')
    for i,p in enumerate([0.25,0.5,0.75,1.0]): a.scatter(i,0,s=p*60,c='lightgrey',edgecolors='grey',linewidths=0.3); a.text(i,-0.9,f'{int(p*100)}%',ha='center',fontsize=6)
    a.set_xlim(-0.5,3.5); a.set_ylim(-1.5,0.8); a.text(1.5,0.7,'% cells expressing',ha='center',fontsize=6)
grp=[(k,s) for k in ["KA'","KA''"] for s in st]

core=['gata2a','gata3','tal1','tal2','sox1a','sox1b','nkx6.1','insm1a']
fig=plt.figure(figsize=(7.2,7.6)); G=gs.GridSpec(3,1,figure=fig,height_ratios=[0.55,1.1,0.75],hspace=0.62)
# A: terminal identity genes
ax=fig.add_subplot(G[0]); lab(ax,'A',-0.06)
dot(ax,['gad1b','gad2','slc32a1','pkd2l1','pkd1l2a','sst1.1','urp1','urp2'],[("KA'",None),("KA''",None)])
ax.set_ylim(1.6,-1.0); ax.axvline(4.5,color='grey',lw=0.5,ls='--'); ax.text(2,-0.75,'shared',ha='center',fontsize=7); ax.text(6,-0.75,'subtype-specific',ha='center',fontsize=7)
ax.set_xticks(range(8),['gad1b','gad2','slc32a1','pkd2l1','pkd1l2a','sst1.1','urp1','urp2'],rotation=0,style='italic'); ax.set_xlim(-0.6,9.9)
dotlegend(fig,0.83,0.815)
# B: shared TFs
ax=fig.add_subplot(G[1]); lab(ax,'B',-0.06)
pos=np.arange(len(core))*3
for j,g in enumerate(core):
    x=expr(g)
    for d,(m,c) in enumerate([(isA,C1),(~isA,C2)]):
        v=ax.violinplot(x[m],positions=[pos[j]+d*1.1],widths=1.0,showextrema=False)
        for b in v['bodies']: b.set_facecolor(c); b.set_alpha(0.75); b.set_edgecolor('none')
        ax.plot([pos[j]+d*1.1],[x[m].mean()],'k_',ms=8)
    pa=PB.loc[g,'padj']; fc=PB.loc[g,'log2FoldChange']; star='***' if pa<0.001 else '**' if pa<0.01 else '*' if pa<0.05 else 'n.s.'
    ax.text(pos[j]+0.55,4.75,f'{star}\n{fc:+.2f}',ha='center',fontsize=6.5)
ax.set_xticks(pos+0.55,core,style='italic'); ax.set_ylabel('log normalised expression'); ax.set_ylim(0,5.4); ax.set_xlim(pos[0]-1,pos[-1]+2.1)
ax.legend([plt.Rectangle((0,0),1,1,fc=C1),plt.Rectangle((0,0),1,1,fc=C2)],['KA′','KA″'],frameon=False,ncol=2,loc='upper right',bbox_to_anchor=(1,1.16))
# C: per-stage log2FC (stages x genes, aligned with B)
ax=fig.add_subplot(G[2]); lab(ax,'C',-0.06)
F=pd.DataFrame({s:[np.log2((np.expm1(expr(g)[(K.obs.stage==s).values&~isA]).mean()+0.01)/(np.expm1(expr(g)[(K.obs.stage==s).values&isA]).mean()+0.01)) for g in core] for s in st},index=core).T
im=ax.imshow(F.values,cmap='RdBu_r',vmin=-2,vmax=2,aspect='auto'); ax.set_xticks(range(len(core)),core,style='italic'); ax.set_yticks(range(4),[s.replace('dpf',' dpf') for s in st])
for i in range(4):
    for j in range(len(core)): ax.text(j,i,f'{F.values[i,j]+0.0:.1f}'.replace('-0.0','0.0'),ha='center',va='center',fontsize=6.5)
cb=plt.colorbar(im,ax=ax,shrink=0.9,pad=0.02); cb.set_label('log2 FC KA″/KA′',fontsize=7); ax.spines[:].set_visible(False)
fig.savefig('pub/Figure2.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure2.pdf',bbox_inches='tight'); plt.close()
