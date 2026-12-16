import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.gridspec as gs, warnings; warnings.filterwarnings("ignore")
from adjustText import adjust_text
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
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
fig.savefig('pub/Figure4.png',dpi=300,bbox_inches='tight'); fig.savefig('pub/Figure4.pdf',bbox_inches='tight'); plt.close()

# ---------- Figure 6: summary model
I=lambda g: r'$\it{'+g+'}$'
fig=plt.figure(figsize=(7.2,3.9)); ax=fig.add_axes([0,0,1,1]); ax.axis('off'); ax.set_xlim(0,20); ax.set_ylim(0,10.4)
def box(x,y,w,h,t,fc,fs=7.2): ax.add_patch(plt.Rectangle((x,y),w,h,fc=fc,ec='k',lw=0.6)); ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,linespacing=1.5)
box(0.2,7.9,5.6,2.3,'pMN progenitor ('+I('olig2')+')\nfirst: '+I('gata3')+', '+I('tal1'),'#dbe6f4')
box(14.2,7.9,5.6,2.3,'lateral floor plate ('+I('nkx2.2a/b')+')\nfirst: '+I('gata2a')+', '+I('tal2'),'#f6d8dc')
box(6.6,7.9,6.8,2.3,'later: shared TF core\n'+' · '.join(I(g) for g in ['gata2a','gata3','tal1','tal2'])+'\n'+' · '.join(I(g) for g in ['sox1a/b','nkx6.1','insm1a']),'#eeeeee')
box(0.2,2.9,8.6,4.1,"KA′\nhigher "+I('gata3')+", "+I('sox1a')+", "+I('sox1b')+"\nhigher "+I('her6')+"\nalso: "+I('zbtb16b')+", "+I('smad1')+", "+I('tcf21')+"\nlater maturation",'#dbe6f4')
box(11.2,2.9,8.6,4.1,"KA″\nretains "+I('foxa2')+", "+I('nkx2.2a/b')+"\nearlier maturation\nfrom 2 dpf: higher "+I('id4')+",\n"+I('id4')+" co-varies with "+I('tal1')+" and "+I('gata2a'),'#f6d8dc')
box(2.5,0.1,15.0,2.0,'shared output: '+', '.join(I(g) for g in ['gad1b','gad2','slc32a1','pkd2l1','pkd1l2a'])+'\nsubtype output: '+I('sst1.1')+' (KA′)  |  '+I('urp1')+', '+I('urp2')+' (KA″)','white')
kw=dict(arrowprops=dict(arrowstyle='->',lw=0.8))
ax.annotate('',(3.0,7.0),(3.0,7.9),**kw); ax.annotate('',(17.0,7.0),(17.0,7.9),**kw)
ax.annotate('',(7.0,7.0),(8.5,7.9),**kw); ax.annotate('',(13.0,7.0),(11.5,7.9),**kw)
ax.annotate('',(6.5,2.1),(4.5,2.9),**kw); ax.annotate('',(13.5,2.1),(15.5,2.9),**kw)
fig.savefig('pub/Figure6.png',dpi=300,bbox_inches='tight'); fig.savefig('pub/Figure6.pdf',bbox_inches='tight'); plt.close()
