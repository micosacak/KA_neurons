"""Extract Daniocell clusters glia.30 (KA neurons) and glia.22 (lateral floor plate)
from Daniocell2023_SeuratV4.rds without loading the object into memory.
Usage: python 01_extract_KA_cells.py Daniocell2023_SeuratV4.rds outdir"""
import sys, os, struct, csv
from rdsread import Reader
rds, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
o = Reader(rds).item()
m = o.attr['assays'].v[0].attr['data']                      # RNA@data (log-normalised dgCMatrix)
I, X, p = m.attr['i'].v, m.attr['x'].v, m.attr['p'].v
genes = m.attr['Dimnames'].v[0].v; cells = m.attr['Dimnames'].v[1].v
md = o.attr['meta.data']; names = md.attr['names'].v
cl = md.v[names.index('cluster')].v
sel = [j for j, c in enumerate(cl) if c in ('glia.30', 'glia.22')]
f = open(rds, 'rb'); trip = []
for k, j in enumerate(sel):
    a, b = p[j], p[j+1]; n = b - a
    f.seek(I.off + 4*a); ii = struct.unpack(f'>{n}i', f.read(4*n))
    f.seek(X.off + 8*a); xx = struct.unpack(f'>{n}d', f.read(8*n))
    trip += [(g+1, k+1, x) for g, x in zip(ii, xx)]
with open(f'{out}/dc_data.mtx', 'w') as w:
    w.write('%%MatrixMarket matrix coordinate real general\n'); w.write(f'{len(genes)} {len(sel)} {len(trip)}\n')
    for g, c, x in trip: w.write(f'{g} {c} {x:.6g}\n')
open(f'{out}/dc_genes.txt', 'w').write('\n'.join(genes) + '\n')
def val(c, i):
    v = c.v[i]
    return c.attr['levels'].v[v-1] if 'levels' in c.attr else v
with open(f'{out}/dc_meta.csv', 'w', newline='') as w:
    cw = csv.writer(w); cw.writerow(['cell'] + names)
    for j in sel: cw.writerow([cells[j]] + [val(md.v[q], j) for q in range(len(names))])
print(len(sel), 'cells extracted')
# counts are recovered downstream as expm1(data) * nCount_RNA / 1e4
