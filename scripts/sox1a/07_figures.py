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
# ---------- Figure 1
fig=plt.figure(figsize=(7.2,6.2)); G=gs.GridSpec(3,4,figure=fig,hspace=0.55,wspace=0.35)
ax=fig.add_subplot(G[0:2,0:2])
ax.scatter(U[isA,0],U[isA,1],s=2,c=C1,lw=0,label="KA′ (n=%d)"%isA.sum()); ax.scatter(U[~isA,0],U[~isA,1],s=2,c=C2,lw=0,label="KA″ (n=%d)"%(~isA).sum())
ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2');ax.legend(frameon=False,markerscale=4,loc='upper left',fontsize=7); lab(ax,'A')
ax=fig.add_subplot(G[0:2,2:4]); cols=dict(zip(st,['#fdae61','#abd9e9','#2c7bb6','#5e3c99']))
for s in st: m=(K.obs.stage==s).values; ax.scatter(U[m,0],U[m,1],s=2,c=cols[s],lw=0,label=s.replace('dpf',' dpf'))
ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP1');ax.legend(frameon=False,markerscale=4,loc='upper left',fontsize=7); lab(ax,'B')
for i,g in enumerate(['sst1.1','urp1','foxa2','nkx2.2a']):
    ax=fig.add_subplot(G[2,i]); x=expr(g); o=np.argsort(x); ax.scatter(U[o,0],U[o,1],c=x[o],s=1,cmap='Reds',lw=0,vmin=0,vmax=np.percentile(x[x>0],99))
    ax.set_title(g,style='italic'); ax.set_xticks([]);ax.set_yticks([])
    if i==0: lab(ax,'C',-0.2)
fig.savefig('pub/Figure1.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure1.pdf',bbox_inches='tight'); plt.close()
# ---------- Figure 2
core=['gata2a','gata3','tal1','tal2','sox1a','sox1b','nkx6.1','insm1a']
fig=plt.figure(figsize=(7.2,6.8)); G=gs.GridSpec(2,2,figure=fig,height_ratios=[1.1,1],width_ratios=[1.1,1],hspace=0.45,wspace=0.45)
ax=fig.add_subplot(G[0,:]); lab(ax,'A',-0.06)
pos=np.arange(len(core))*3
for j,g in enumerate(core):
    x=expr(g)
    for d,(m,c) in enumerate([(isA,C1),(~isA,C2)]):
        v=ax.violinplot(x[m],positions=[pos[j]+d*1.1],widths=1.0,showextrema=False)
        for b in v['bodies']: b.set_facecolor(c); b.set_alpha(0.75); b.set_edgecolor('none')
        ax.plot([pos[j]+d*1.1],[x[m].mean()],'k_',ms=8)
    pa=PB.loc[g,'padj']; fc=PB.loc[g,'log2FoldChange']; star='***' if pa<0.001 else '**' if pa<0.01 else '*' if pa<0.05 else 'n.s.'
    ax.text(pos[j]+0.55,4.75,f'{star}\n{fc:+.2f}',ha='center',fontsize=6.5)
ax.set_xticks(pos+0.55,core,style='italic'); ax.set_ylabel('log normalised expression'); ax.set_ylim(0,5.4)
ax.legend([plt.Rectangle((0,0),1,1,fc=C1),plt.Rectangle((0,0),1,1,fc=C2)],['KA′','KA″'],frameon=False,ncol=2,loc='upper right',bbox_to_anchor=(1,1.16))
ax=fig.add_subplot(G[1,0]); lab(ax,'B',-0.35)
F=pd.DataFrame({s:[np.log2((np.expm1(expr(g)[(K.obs.stage==s).values&~isA]).mean()+0.01)/(np.expm1(expr(g)[(K.obs.stage==s).values&isA]).mean()+0.01)) for g in core] for s in st},index=core)
im=ax.imshow(F.values,cmap='RdBu_r',vmin=-2,vmax=2,aspect='auto'); ax.set_yticks(range(len(core)),core,style='italic'); ax.set_xticks(range(4),[s.replace('dpf',' dpf') for s in st])
for i in range(len(core)):
    for j in range(4): ax.text(j,i,f'{F.values[i,j]:.1f}',ha='center',va='center',fontsize=6)
cb=plt.colorbar(im,ax=ax,shrink=0.8); cb.set_label('log2 FC KA″/KA′',fontsize=7); ax.spines[:].set_visible(False)
ax=fig.add_subplot(G[1,1]); lab(ax,'C',-0.25)
dot(ax,['gad1b','gad2','slc32a1','pkd2l1','pkd1l2a','sst1.1','urp1','urp2'],[("KA'",None),("KA''",None)])
ax.set_ylim(1.6,-1.0); ax.axvline(4.5,color='grey',lw=0.5,ls='--'); ax.text(2,-0.75,'shared',ha='center',fontsize=7); ax.text(6,-0.75,'subtype-specific',ha='center',fontsize=7)
fig.savefig('pub/Figure2.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure2.pdf',bbox_inches='tight'); plt.close()
# ---------- Figure 3
fig=plt.figure(figsize=(7.2,7.4)); G=gs.GridSpec(2,1,figure=fig,height_ratios=[1,1.05],hspace=0.5)
ax=fig.add_subplot(G[0]); lab(ax,'A',-0.07)
T=PB[PB.TF].dropna(subset=['padj']); y=-np.log10(T.padj.clip(lower=1e-30)); sig=(T.padj<0.05)&(T.log2FoldChange.abs()>1)
ax.scatter(T.log2FoldChange[~sig],y[~sig],s=4,c='lightgrey',lw=0)
up=sig&(T.log2FoldChange>0); dn=sig&(T.log2FoldChange<0)
ax.scatter(T.log2FoldChange[up],y[up],s=7,c=C2,lw=0); ax.scatter(T.log2FoldChange[dn],y[dn],s=7,c=C1,lw=0)
ax.axhline(-np.log10(0.05),ls=':',c='grey',lw=0.6); [ax.axvline(v,ls=':',c='grey',lw=0.6) for v in (-1,1)]
ax.set_xlabel('log2 fold change KA″ / KA′ (pseudobulk, stage-paired)'); ax.set_ylabel('−log10 adjusted P'); ax.set_ylim(-1,34)
ax.text(0.99,0.40,f'{int(up.sum())} TFs higher in KA″',transform=ax.transAxes,ha='right',color=C2,fontsize=8)
ax.text(0.01,0.40,f'{int(dn.sum())} TFs higher in KA′',transform=ax.transAxes,color=C1,fontsize=8)
labs=['foxa2','nkx2.2a','nkx2.2b','sox13','foxp2','sox5','myca','arid3a','insm1b','gata3','sox1a','sox1b','her6','zbtb16b','smad1','tcf21','hoxb8a','id4','id2b']
txt=[ax.text(T.loc[g,'log2FoldChange'],y[g],g,fontsize=6.5,style='italic') for g in labs]
txt+= [ax.text(0.45,13.2,r'$\it{gata2a}$, $\it{tal1}$, $\it{tal2}$ (n.s.)',fontsize=6.5,ha='center')]
ax.annotate('',(0.12,0.5),(0.4,12.8),arrowprops=dict(arrowstyle='-',lw=0.4,color='grey'))
adjust_text(txt[:-1],ax=ax,arrowprops=dict(arrowstyle='-',lw=0.3,color='grey'),expand=(1.4,1.8))
ax=fig.add_subplot(G[1]); lab(ax,'B',-0.07)
dot(ax,['foxa2','nkx2.2a','nkx2.2b','sox13','foxp2','foxp4','sox5','arid3a','myca','prox1a','zbtb16b','nr2f1b','tcf21','smad1','sall2','her6','sox1a','hoxb8a'],grp)
ax.axvline(9.5,color='grey',lw=0.5,ls='--'); ax.text(4.5,-0.9,'higher in KA″',ha='center',fontsize=7,color=C2); ax.text(13.5,-0.9,'higher in KA′',ha='center',fontsize=7,color=C1); ax.set_ylim(7.5,-1.2)
dotlegend(fig,0.86,0.40)
fig.savefig('pub/Figure3.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure3.pdf',bbox_inches='tight'); plt.close()
# ---------- Figure 4
S=pd.read_csv('pub/covariation_subsample_long.csv')
fig=plt.figure(figsize=(7.2,9.8)); G=gs.GridSpec(3,1,figure=fig,height_ratios=[1,0.95,1.0],hspace=0.5)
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
ax.axvline(0,c='grey',lw=0.6); ax.set_yticks(range(len(pairs)),[p.replace('~',' ~ ') for p in pairs],style='italic'); ax.invert_yaxis()
ax.set_xlabel('co-variation across stage-matched metacells (r, 95% subsampling interval)')
ax.legend([plt.Line2D([],[],c=C1),plt.Line2D([],[],c=C2)],['KA′','KA″'],frameon=False,fontsize=7,loc='lower right')
ax=fig.add_subplot(G[2]); lab(ax,'C',-0.07); ax.axis('off'); ax.set_xlim(0,20); ax.set_ylim(0,10)
def box(x,y,w,h,t,fc,fs=6.8): ax.add_patch(plt.Rectangle((x,y),w,h,fc=fc,ec='k',lw=0.6)); ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,linespacing=1.4)
box(0.2,7.7,5.6,2.1,'pMN progenitor\n(olig2)','#dbe6f4'); box(14.2,7.7,5.6,2.1,'lateral floor plate\n(nkx2.2a/b, nkx2.9)','#f6d8dc')
box(6.6,7.7,6.8,2.1,'shared TF core\ngata2a · gata3 · tal1 · tal2\nsox1a/b · nkx6.1 · insm1a','#eeeeee')
box(0.2,2.9,8.6,3.9,"KA′\nhigher gata3, sox1a, sox1b\nhigher her6\nalso: zbtb16b, smad1, tcf21",'#dbe6f4')
box(11.2,2.9,8.6,3.9,"KA″\nretains foxa2, nkx2.2a/b\nhigher id4, id2b, hes6\nid4 co-varies with tal1 and gata2a\nalso: sox13, foxp2, sox5",'#f6d8dc')
box(2.5,0.1,15.0,1.9,'shared output: gad1b, gad2, slc32a1, pkd2l1, pkd1l2a\nsubtype output: sst1.1 (KA′)  |  urp1, urp2 (KA″)','white')
kw=dict(arrowprops=dict(arrowstyle='->',lw=0.8))
ax.annotate('',(3.0,6.8),(3.0,7.7),**kw); ax.annotate('',(17.0,6.8),(17.0,7.7),**kw)
ax.annotate('',(7.0,6.8),(8.5,7.7),**kw); ax.annotate('',(13.0,6.8),(11.5,7.7),**kw)
ax.annotate('',(6.5,2.0),(4.5,2.9),**kw); ax.annotate('',(13.5,2.0),(15.5,2.9),**kw)
fig.savefig('pub/Figure4.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure4.pdf',bbox_inches='tight'); plt.close()
print('ok')
