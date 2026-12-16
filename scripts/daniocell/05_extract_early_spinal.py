# Extract all Daniocell spinal cord cells up to 36 hpf (17 clusters with tissue 'spinal cord'
# + the two spinal oligodendrocyte precursor clusters glia.20/glia.23) by stream-reading the .rds.
# Requires rdsread.py and the index produced by 01_extract_KA_cells.py. Adapt paths below.
import pickle,sys,csv; sys.path.insert(0,'.')
from rdsread import *
import numpy as np
rds='Daniocell2023_SeuratV4.rds'; ann_csv='cluster_annotations.csv'; out='./'
o=pickle.load(open('daniocell_index.pkl','rb'))
m=o.attr['assays'].v[0].attr['data']; I,X,p=m.attr['i'].v,m.attr['x'].v,m.attr['p'].v
genes=m.attr['Dimnames'].v[0].v; cells=m.attr['Dimnames'].v[1].v
md=o.attr['meta.data']; names=md.attr['names'].v; cl=md.v[names.index('cluster')].v; hpf=md.v[names.index('hpf')].v
ann={r['clust']:r for r in csv.DictReader(open(ann_csv,encoding='utf-8-sig'))}
sp={c for c,r in ann.items() if r['tissue']=='spinal cord' or ('spinal cord' in r['identity.sub'] and r['tissue']=='glial')}
sel=[j for j,c in enumerate(cl) if c in sp and hpf[j]<=36]
f=open(rds,'rb'); ind=[]; dat=[]; ptr=[0]
for j in sel:
    a,b=p[j],p[j+1]; n=b-a
    f.seek(I.off+4*a); ind.append(np.frombuffer(f.read(4*n),dtype='>i4').astype(np.int32))
    f.seek(X.off+8*a); dat.append(np.frombuffer(f.read(8*n),dtype='>f8').astype(np.float32))
    ptr.append(ptr[-1]+n)
np.savez_compressed(out+'early_csc.npz',indices=np.concatenate(ind),data=np.concatenate(dat),indptr=np.array(ptr,dtype=np.int64),shape=np.array([len(genes),len(sel)]))
def val(c,i):
    v=c.v[i]; return c.attr['levels'].v[v-1] if 'levels' in c.attr else v
with open(out+'early_meta.csv','w',newline='') as w:
    cw=csv.writer(w); cw.writerow(['cell']+names)
    for j in sel: cw.writerow([cells[j]]+[val(md.v[q],j) for q in range(len(names))])
print(len(sel),'cells', ptr[-1],'nnz')
