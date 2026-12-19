import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':['Liberation Sans','DejaVu Sans'],'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
C1,C2='#3B6FB6','#D1495B'; st=['1dpf','2dpf','3dpf','5dpf']; xl=['1','2','3','5']
P=pd.read_csv('pub/stage_markers.csv'); C=pd.read_csv('pub/stage_covariation.csv')
fig,axs=plt.subplots(2,3,figsize=(7.2,4.8)); plt.subplots_adjust(wspace=0.45,hspace=0.6)
def line(ax,g,title):
    for k,c,l in [("KA'",C1,'KA′'),("KA''",C2,'KA″')]:
        v=[P[(P.stage==s)&(P.subtype==k)]['%'+g].values[0] for s in st]
        ax.plot(xl,v,'o-',c=c,ms=4,lw=1.2,label=l)
    ax.set_title(title,style='italic' if title==g else 'normal'); ax.set_ylim(0,105); ax.set_xlabel('dpf'); ax.set_ylabel('% cells')
for ax,g in zip(axs[0],['gad1b','pkd2l1','sv2a']): line(ax,g,g)
axs[0,0].legend(frameon=False,fontsize=7,loc='lower right')
axs[0,0].text(-0.35,1.12,'A',transform=axs[0,0].transAxes,fontsize=12,fontweight='bold')
line(axs[1,0],'id4','id4'); axs[1,0].text(-0.35,1.12,'B',transform=axs[1,0].transAxes,fontsize=12,fontweight='bold')
for ax,pair,t in [(axs[1,1],'id4~tal1','id4–tal1'),(axs[1,2],'id4~gata2a','id4–gata2a')]:
    for k,c,o in [('KA1',C1,-0.12),('KA2',C2,0.12)]:
        d=C[C.pair==pair]
        x=np.arange(4)+o; ax.errorbar(x,d[k+'_median'],yerr=[d[k+'_median']-d[k+'_lo'],d[k+'_hi']-d[k+'_median']],fmt='o',c=c,ms=4,lw=1.2,capsize=2)
    ax.axhline(0,c='grey',lw=0.6); ax.set_xticks(range(4),xl); ax.set_xlabel('dpf'); ax.set_ylabel('co-variation (r)'); ax.set_title(t,style='italic'); ax.set_ylim(-0.4,0.9)
    for i,s in enumerate(st):
        p=d[d.stage==s].p_diff.values[0]; ax.text(i,0.84,'**' if p<0.01 else ('*' if p<0.05 else ('n.s.' if p>=0.1 else f'{p:.2f}')),ha='center',fontsize=6.5)
axs[1,1].text(-0.35,1.12,'C',transform=axs[1,1].transAxes,fontsize=12,fontweight='bold')
fig.savefig('pub/FigureS2.png',dpi=600,bbox_inches='tight'); fig.savefig('pub/FigureS2.pdf',bbox_inches='tight')
