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
    a=fig.add_axes([x,y,0.12,0.06]); a.axis('off')
    for i,p in enumerate([0.25,0.5,0.75,1.0]): a.scatter(i,0,s=p*60,c='lightgrey',edgecolors='grey',linewidths=0.3); a.text(i,-0.9,f'{int(p*100)}%',ha='center',fontsize=6)
    a.set_xlim(-0.5,3.5); a.set_ylim(-1.5,0.8); a.text(1.5,0.7,'% cells expressing',ha='center',fontsize=6)
grp=[(k,s) for k in ["KA'","KA''"] for s in st]
# ---------- Figure 4
S=pd.read_csv('pub/covariation_subsample_long.csv')
fig=plt.figure(figsize=(7.2,6.6)); G=gs.GridSpec(2,1,figure=fig,height_ratios=[1,0.95],hspace=0.5)
ax=fig.add_subplot(G[0]); lab(ax,'A',-0.07)
dot(ax,['her6','zbtb16b','skib','sox21b','cbfa2t3','zfpm1','tcf3b','tcf12','id4','id2b','id2a','hes6','bhlhe40','zbtb16a','lmo1'],grp)
ax.axvline(4.5,color='grey',lw=0.5,ls='--'); ax.axvline(7.5,color='grey',lw=0.5,ls='--'); ax.set_ylim(7.5,-1.3)
for xx,t,c in [(2,'KA′-biased',C1),(6,'shared',"k"),(11,'KA″-biased',C2)]: ax.text(xx,-1.0,t,ha='center',fontsize=7,color=c)
ax=fig.add_subplot(G[1]); lab(ax,'B',-0.07)
pairs=['her6~sox1b','skib~gata3','zfpm1~gata3','her6~gata3','id4~tal1','id4~gata2a','id2b~nkx6.1','hes6~tal1']
for i,p in enumerate(pairs):
    for d,(k,c) in enumerate([("KA'",C1),("KA''",C2)]):
        r=S[(S.pair==p)&(S.subtype==k)].iloc[0]; yy=i+(d-0.5)*0.32
        ax.plot([r.lo,r.hi],[yy,yy],c=c,lw=1.5); ax.plot([(r.lo+r.hi)/2],[yy],'o',c=c,ms=3)
ax.axvline(0,c='grey',lw=0.6); ax.set_yticks(range(len(pairs)),[p.replace('~','–') for p in pairs],style='italic'); ax.invert_yaxis()
ax.set_xlabel('co-variation across stage-matched metacells (r, 95% subsampling interval)')
ax.legend([plt.Line2D([],[],c=C1),plt.Line2D([],[],c=C2)],['KA′','KA″'],frameon=False,fontsize=7,loc='lower right')
fig.savefig('pub/Figure4.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure4.pdf',bbox_inches='tight'); plt.close()
# Figure 6 (working model) is drawn by 12_figure6_model.py.
