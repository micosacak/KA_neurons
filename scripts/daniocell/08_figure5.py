import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':['Liberation Sans','DejaVu Sans'],'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
C1,C2='#3B6FB6','#D1495B'
T=pd.read_csv('early_lineage_time.csv')
genes=['gata3','tal1','gata2a','tal2']
fig,axs=plt.subplots(1,3,figsize=(7.4,2.8),gridspec_kw={'width_ratios':[1.2,1.2,1.2]}); plt.subplots_adjust(wspace=0.5)
# A: precursors pooled 14-24 hpf (definition B)
R=pd.read_csv('early_lineage_TF_onset.csv'); R=R[R.definition.str.startswith('B')]
v1=[float(R[R.gene==g].KA1_lineage.values[0].split('%')[0]) for g in genes]; v2=[float(R[R.gene==g].KA2_lineage.values[0].split('%')[0]) for g in genes]
x=np.arange(4); ax=axs[0]
ax.bar(x-0.2,v1,0.4,color=C1,label=r'pMN-marker-positive ($\it{olig2}$+) precursors'); ax.bar(x+0.2,v2,0.4,color=C2,label='LFP-marker-positive precursors')
for i,g in enumerate(genes):
    p=float(R[R.gene==g].fisher_p.values[0]); ax.text(i,max(v1[i],v2[i])+4,'***' if p<1e-3 else '**',ha='center',fontsize=7)
ax.set_xticks(x,genes,style='italic',rotation=30); ax.set_ylabel('% cells'); ax.set_ylim(0,100); ax.set_title('Nascent precursors, ≤24 hpf',fontsize=8)
ax.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=1)
ax.text(-0.3,1.08,'A',transform=ax.transAxes,fontsize=12,fontweight='bold')
# B: time resolved
ax=axs[1]; wins=['14–16 hpf','18–21 hpf','24 hpf']
for g,ls in [('gata3','-'),('tal2','--')]:
    for lab,c in [("KA'-lineage",C1),("KA''-lineage",C2)]:
        y=[T[(T.window==w)&(T.lineage==lab)][g].values[0] for w in wins]
        ax.plot(range(3),y,ls,c=c,marker='o',ms=3.5,lw=1.2,label=r'$\it{'+g+'}$'+f" ({'pMN' if lab.startswith('KA\'-') else 'LFP'})")
ax.set_xticks(range(3),['14–16','18–21','24']); ax.set_xlabel('hpf'); ax.set_ylabel('% cells'); ax.set_ylim(0,100); ax.set_title('Precursors over time',fontsize=8)
ax.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.5,-0.3),ncol=2)
ax.text(-0.3,1.08,'B',transform=ax.transAxes,fontsize=12,fontweight='bold')
# C: formed KA (Daniocell <=24hpf) and sox1a 1 dpf
ax=axs[2]
f1=[96,81,56,93]; f2=[74,100,79,100]
ax.bar(x-0.2,f1,0.4,color=C1); ax.bar(x+0.2,f2,0.4,color=C2)
ax.set_xticks(x,genes,style='italic',rotation=30); ax.set_ylim(0,100); ax.set_ylabel('% cells'); ax.set_title('Formed KA neurons, ≤24 hpf',fontsize=8)
ax.legend([plt.Rectangle((0,0),1,1,fc=C1),plt.Rectangle((0,0),1,1,fc=C2)],['KA′','KA″'],frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=2)
ax.text(-0.3,1.08,'C',transform=ax.transAxes,fontsize=12,fontweight='bold')
fig.savefig('pub/Figure5.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/Figure5.pdf',bbox_inches='tight')
