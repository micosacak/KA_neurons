import numpy as np, pandas as pd, scanpy as sc
from scipy.stats import fisher_exact
E=sc.read('early_le24.h5ad')
GL=['foxn4','olig2','nkx2.2a','nkx2.2b','nkx2.9','foxa2','gata3','gata2a','tal1','tal2','vsx1','vsx2','sim1a','elavl3','neurod4','mnx1','pkd2l1','id4','sox2','her6']
P={g:np.asarray(E[:,g].X.todense()).ravel()>0 for g in GL}
lfp=P['nkx2.2a']|P['nkx2.2b']|P['nkx2.9']|P['foxa2']; ka_tf=P['gata3']|P['gata2a']|P['tal1']|P['tal2']; nonV2=~(P['vsx1']|P['vsx2'])
defs={
 'A: base':(lfp&ka_tf&nonV2&~P['olig2'], P['olig2']&ka_tf&nonV2&~lfp),
 'B: no sim1a (no V3)':(lfp&ka_tf&nonV2&~P['olig2']&~P['sim1a'], P['olig2']&ka_tf&nonV2&~lfp&~P['sim1a']),
 'C: B + neuronal (elavl3 or neurod4)':(lfp&ka_tf&nonV2&~P['olig2']&~P['sim1a']&(P['elavl3']|P['neurod4']), P['olig2']&ka_tf&nonV2&~lfp&~P['sim1a']&(P['elavl3']|P['neurod4'])),
 'D: B, excluding KA cluster (pure precursors)':(lfp&ka_tf&nonV2&~P['olig2']&~P['sim1a']&(E.obs.cluster!='glia.30').values, P['olig2']&ka_tf&nonV2&~lfp&~P['sim1a']&(E.obs.cluster!='glia.30').values),
 'E: D, also excluding medial floor plate (glia.15) and hindbrain motor neurons (glia.11)':(lfp&ka_tf&nonV2&~P['olig2']&~P['sim1a']&~E.obs.cluster.isin(['glia.30','glia.15','glia.11']).values, P['olig2']&ka_tf&nonV2&~lfp&~P['sim1a']&~E.obs.cluster.isin(['glia.30','glia.15','glia.11']).values),
}
rows=[]
for k,(m2,m1) in defs.items():
    for g in ['gata3','tal1','gata2a','tal2','id4']:
        a=int(P[g][m1].sum()); b=int(m1.sum()); c=int(P[g][m2].sum()); d=int(m2.sum())
        OR,p=fisher_exact([[a,b-a],[c,d-c]])
        rows.append(dict(definition=k,gene=g,KA1_lineage=f'{100*a/b:.0f}% ({a}/{b})',KA2_lineage=f'{100*c/d:.0f}% ({c}/{d})',fisher_p=f'{p:.1e}'))
R=pd.DataFrame(rows); pd.set_option('display.width',200); print(R.to_string(index=False)); R.to_csv('early_lineage_TF_onset.csv',index=False)
# time resolved, definition B
m2,m1=defs['B: no sim1a (no V3)']
bins={'14–16 hpf':E.obs.hpf.isin([14,16]).values,'18–21 hpf':E.obs.hpf.isin([18,21]).values,'24 hpf':(E.obs.hpf==24).values}
print('\ntime-resolved (definition B):')
T=[]
for bn,bm in bins.items():
    for lab,m in [("KA'-lineage",m1),("KA''-lineage",m2)]:
        mm=m&bm; T.append(dict(window=bn,lineage=lab,n=int(mm.sum()),**{g:round(100*P[g][mm].mean()) if mm.sum() else None for g in ['gata3','tal1','gata2a','tal2']}))
T=pd.DataFrame(T); print(T.to_string(index=False)); T.to_csv('early_lineage_time.csv',index=False)
E.obs['lineageB']=np.where(m2,"KA''-lineage",np.where(m1,"KA'-lineage",'other')); E.write('early_le24.h5ad')

m_pre=P['olig2']&ka_tf&~lfp&~P['sim1a']
print('olig2+TF+ nonLFP cells:',m_pre.sum(),' vsx1/2+ among them:',(m_pre&~nonV2).sum(),' foxn4+ among them:',(m_pre&P['foxn4']).sum(), ' foxn4+ in final pMN group:',(m1&P['foxn4']).sum())
