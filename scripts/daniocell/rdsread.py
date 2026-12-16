"""Minimal streaming reader for uncompressed R .rds (XDR) files.
Large numeric vectors are not loaded; their file offset is recorded (Lazy) so that
single columns of a dgCMatrix can be read on demand."""
import struct, sys
sys.setrecursionlimit(100000)
LAZY_MIN=2_000_000
class Lazy:
    def __init__(s,t,off,n,w): s.t,s.off,s.n,s.w=t,off,n,w
class R:
    def __init__(s,t,v=None,attr=None): s.t,s.v,s.attr=t,v,attr or {}
class Reader:
    def __init__(s,path):
        s.f=open(path,'rb',buffering=1<<20); s.refs=[]
        assert s.f.read(2)==b'X\n', 'file must be an uncompressed (XDR) rds'
        ver=s.i(); s.i(); s.i()
        if ver==3: n=s.i(); s.f.read(n)
    def i(s): return struct.unpack('>i',s.f.read(4))[0]
    def length(s):
        n=s.i()
        if n==-1: u=s.i(); l=s.i(); n=(u<<32)+(l&0xffffffff)
        return n
    def attrs(s):
        pl=s.item(); return pl if isinstance(pl,dict) else {}
    def item(s):
        flags=s.i(); t=flags&0xFF; has_attr=flags&(1<<9); has_tag=flags&(1<<10)
        if t==255:
            idx=flags>>8
            if idx==0: idx=s.i()
            return s.refs[idx-1]
        if t in (254,253,252,251,250,242,241): return None
        if t in (249,248,247):
            s.i(); n=s.i(); v=[s.item() for _ in range(n)]; o=R(t,v); s.refs.append(o); return o
        if t==1:
            o=R(1); s.refs.append(o); o.v=s.item(); return o
        if t==4:
            o=R(4); s.refs.append(o); s.i(); s.item(); fr=s.item(); ht=s.item(); s.item(); o.v=(fr,ht); return o
        if t in (2,6,3,5,17,240,239):
            items=[]
            while True:
                if has_attr: s.attrs()
                tag=s.item() if has_tag else None
                car=s.item()
                key=tag.v if isinstance(tag,R) and tag.t==1 else None
                items.append((key,car))
                flags=s.i(); t2=flags&0xFF; has_attr=flags&(1<<9); has_tag=flags&(1<<10)
                if t2 in (2,6,3,5,17,240,239): continue
                if t2==254: break
                s.f.seek(-4,1); s.item(); break
            if t in (2,239) and all(k is not None for k,_ in items): return {k:v for k,v in items}
            return R(t,items)
        if t==22:
            o=R(22); s.refs.append(o); s.item(); s.item()
            if has_attr: o.attr=s.attrs()
            return o
        if t==23:
            o=R(23); s.refs.append(o)
            if has_attr: o.attr=s.attrs()
            return o
        if t in (7,8):
            n=s.i(); s.f.read(n); return R(t)
        if t==9:
            n=s.i()
            return None if n==-1 else s.f.read(n).decode('utf-8','replace')
        if t in (10,13,14,15,24):
            n=s.length(); w={10:4,13:4,14:8,15:16,24:1}[t]
            if n>=LAZY_MIN:
                v=Lazy(t,s.f.tell(),n,w); s.f.seek(n*w,1)
            else:
                b=s.f.read(n*w)
                v=list(struct.unpack(f'>{n}i',b)) if t in (10,13) else (list(struct.unpack(f'>{n}d',b)) if t==14 else b)
            o=R(t,v)
            if has_attr: o.attr=s.attrs()
            return o
        if t in (16,19,20):
            n=s.length(); o=R(t,[s.item() for _ in range(n)])
            if has_attr: o.attr=s.attrs()
            return o
        if t==25:
            o=R(25)
            if has_attr: o.attr=s.attrs()
            return o
        if t==238:
            info=s.item(); state=s.item(); a=s.item(); return R(238,(info,state),a if isinstance(a,dict) else {})
        if t==21:
            reps=[None]*s.i(); s.bc1(reps); o=R(21)
            if has_attr: o.attr=s.attrs()
            return o
        raise ValueError(f'unknown SEXP type {t} at offset {s.f.tell()}')
    def bc1(s,reps):
        s.item(); n=s.i()
        for _ in range(n):
            t=s.i()
            if t==21: s.bc1(reps)
            elif t in (6,2,244,243,240,239): s.bclang(t,reps)
            else: s.item()
    def bclang(s,t,reps):
        if t==243: return reps[s.i()]
        if t in (244,6,2,240,239):
            pos=-1
            if t==244: pos=s.i(); t=s.i()
            if t in (240,239): s.item()
            s.item(); s.bclang(s.i(),reps); s.bclang(s.i(),reps)
            if pos>=0: reps[pos]=True
            return True
        return s.item()
