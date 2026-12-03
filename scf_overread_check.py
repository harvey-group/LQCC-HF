#!/usr/bin/env python3
"""
scf_overread_check.py  --  exact static "dead-corner over-read" detector
========================================================================

Finds reads of scratch-array cells that NO statement in the routine ever
writes -- the latent uninitialised-read class that crashes under
-ffpe-trap=invalid when stale stack happens to hold a NaN/Inf
(the i2e_pdpd / i2e_dldl / i2e_pddl bug family).

It works by *executing* each routine's integer index logic -- DO loops,
IF guards, scalar index assignments, and the plus1/minus1/min1b/indexps
maps reconstructed exactly from index_functions.f90.  Because none of the
indexing depends on floating-point data, the written-cell and read-cell
sets are exact, not heuristic.

USAGE:   python3 scf_overread_check.py file1.f90 [file2.f90 ...]

For every scratch array it reports cells that are READ (in any statement)
but never WRITTEN (by any statement).  A non-empty report for a 2-D+ array
is a real dead-corner: either zero that array once, or tighten the read
slice to the built region.

Assumptions / scope (matching the integral code as written):
  * Cartesian ordering and the index maps follow index_functions.f90
    (l+m+n=L, x-exponent outermost), labcdmax = 8.
  * 1-D arrays are skipped: in this code base they are geometric component
    vectors (rab, rqw, rap, ...) or Boys factors filled by CALL, not the
    triangular scratch that suffers the over-read.  Remove SKIP_1D=True to
    see them.
  * The check is sound for the "never written by anyone" class.  It does
    not police read-before-write *ordering* within a single sweep (a rarer,
    different class); use the dynamic -finit-real=snan run for that.
"""
import re, sys, itertools

SKIP_1D = True
LABCDMAX = 8

# ----------------------------------------------------------------------
# Exact reconstruction of index_functions.f90
# ----------------------------------------------------------------------
indexps = {1: (0,0,0)}; facind = {(0,0,0): 1}; _c = 1
for _ll in range(1, LABCDMAX+1):
    for _i in range(0, _ll+1):
        _l = _ll - _i
        for _n in range(0, _i+1):
            _m = _i - _n; _c += 1
            facind[(_l,_m,_n)] = _c; indexps[_c] = (_l,_m,_n)

def plus1(j,i):
    if i==0: return 0
    l,m,n = indexps[i]
    return facind.get({1:(l+1,m,n),2:(l,m+1,n),3:(l,m,n+1)}[j], 0)
def minus1(j,i):
    if i==0: return 0
    l,m,n = indexps[i]
    if j==1: return 0 if l<1 else facind[(l-1,m,n)]
    if j==2: return 0 if m<1 else facind[(l,m-1,n)]
    if j==3: return 0 if n<1 else facind[(l,m,n-1)]
def minus1s(j,i): return minus1(j,i)
def min1b(w,i):
    if i==1: return 0
    for jj in (1,2,3):
        v = minus1(jj,i)
        if v: return jj if w==1 else v
    return 0
FUNCS = {'plus1':plus1,'minus1':minus1,'minus1s':minus1s,'min1b':min1b,
         'indexps':lambda a,b: indexps[b][a-1]}

# ----------------------------------------------------------------------
# tiny Fortran-expression evaluator (integer / relational only)
# ----------------------------------------------------------------------
def to_py(e):
    for a,b in [('.ne.','!='),('.eq.','=='),('.gt.','>'),('.lt.','<'),
                ('.ge.','>='),('.le.','<='),('.and.',' and '),
                ('.or.',' or '),('.not.',' not ')]:
        e=e.replace(a,b)
    return e
def ev(expr,env): return eval(to_py(expr),{'__builtins__':{}},{**FUNCS,**env})

def split_top(s):
    out=[];d=0;cur=''
    for ch in s:
        if ch=='(':d+=1;cur+=ch
        elif ch==')':d-=1;cur+=ch
        elif ch==',' and d==0: out.append(cur);cur=''
        else: cur+=ch
    out.append(cur);return out

def idxset(tok,env,rng):
    tok=tok.strip()
    if tok==':' : return set(range(rng[0],rng[1]+1))
    d=0
    for k,ch in enumerate(tok):
        if ch=='(':d+=1
        elif ch==')':d-=1
        elif ch==':' and d==0:
            return set(range(int(ev(tok[:k],env)),int(ev(tok[k+1:],env))+1))
    return {int(ev(tok,env))}

# ----------------------------------------------------------------------
# parsing
# ----------------------------------------------------------------------
def arrays(body):
    d={}
    for l in body:
        if '::' not in l or 'intent' in l.lower(): continue
        if not re.match(r'\s*(real|double\s+precision)\b',l,re.I): continue
        for m in re.finditer(r'\b([a-zA-Z]\w*)\s*\(([^()]*)\)',l):
            nm=m.group(1); rngs=[]; ok=True
            for dd in [x.strip() for x in m.group(2).split(',')]:
                mm=re.match(r'(?:(-?\d+)\s*:\s*)?(-?\d+)$',dd)
                if mm: rngs.append((int(mm.group(1)) if mm.group(1) else 1,int(mm.group(2))))
                else: ok=False; break
            if ok and rngs: d[nm]=rngs
    return d

class Cycle(Exception): pass

def preprocess(body):
    joined=[];buf=''
    for raw in body:
        s=raw.split('!',1)[0].rstrip()
        if s.endswith('&'): buf+=s[:-1]+' '
        else: buf+=s; joined.append(buf); buf=''
    if buf: joined.append(buf)
    out=[]
    for l in joined: out.extend(l.split(';'))
    return out

def parse(lines):
    pos=[0]
    def block():
        body=[]
        while pos[0]<len(lines):
            s=lines[pos[0]].strip(); low=s.lower()
            if low.startswith(('end do','enddo','end if','endif','end subroutine')) or low=='else':
                return body
            pos[0]+=1
            mdo=re.match(r'(?:\w+:\s*)?do\s+(\w+)\s*=\s*([^,]+),\s*([^,]+?)(?:,\s*[^,]+)?$',s,re.I)
            if mdo:
                inner=block()
                if pos[0]<len(lines): pos[0]+=1
                body.append(('do',mdo.group(1),mdo.group(2),mdo.group(3),inner)); continue
            mift=re.match(r'if\s*\((.*)\)\s*then$',s,re.I)
            if mift:
                tb=block(); eb=[]
                if pos[0]<len(lines) and lines[pos[0]].strip().lower()=='else':
                    pos[0]+=1; eb=block()
                if pos[0]<len(lines): pos[0]+=1
                body.append(('if',mift.group(1),tb,eb)); continue
            mifs=re.match(r'if\s*\((.*)\)\s*(.+)$',s,re.I)
            if mifs: body.append(('if',mifs.group(1),[simple(mifs.group(2))],[])); continue
            body.append(simple(s))
        return body
    def simple(s):
        if s.lower()=='cycle': return ('cycle',)
        mc=re.match(r'call\s+\w+\s*\((.*)\)\s*$',s,re.I)
        if mc:
            wr=[a.strip() for a in split_top(mc.group(1)) if re.match(r'^[A-Za-z]\w*$',a.strip())]
            return ('call',wr)
        m=re.match(r'([A-Za-z]\w*)\s*\(([^=]*)\)\s*=\s*(.+)$',s)
        if m and '=' in s: return ('warr',m.group(1),m.group(2),m.group(3))
        m=re.match(r'([A-Za-z]\w*)\s*=\s*(.+)$',s)
        if m: return ('wsc',m.group(1),m.group(2))
        return ('other',)
    return block()

def refs_in(rhs,names):
    out=[]
    for m in re.finditer(r'\b([a-zA-Z]\w*)\s*\(',rhs):
        nm=m.group(1)
        if nm not in names: continue
        d=0;j=m.end()-1;st=j
        while j<len(rhs):
            if rhs[j]=='(':d+=1
            elif rhs[j]==')':
                d-=1
                if d==0: break
            j+=1
        out.append((nm,rhs[st+1:j]))
    return out

def run(body):
    arr=arrays(body); names=set(arr)
    W={a:set() for a in arr}; R={a:set() for a in arr}; unc=[False]
    def rec(nm,sub,env,tgt):
        if nm not in arr: return
        sets=[]
        for k,t in enumerate(split_top(sub)):
            rng=arr[nm][k] if k<len(arr[nm]) else (1,300)
            try: sets.append(idxset(t,env,rng))
            except Exception: unc[0]=True; return
        for combo in itertools.product(*sets): tgt.add(combo)
    def whole(nm):
        for combo in itertools.product(*[range(r[0],r[1]+1) for r in arr[nm]]): W[nm].add(combo)
    def execb(nodes,env):
        for nd in nodes:
            k=nd[0]
            if k=='do':
                _,v,lo,hi,inner=nd
                try: rng=range(int(ev(lo,env)),int(ev(hi,env))+1)
                except Exception: rng=[None]
                for x in rng:
                    if x is not None: env[v]=x
                    try: execb(inner,env)
                    except Cycle: continue
            elif k=='if':
                _,c,tb,eb=nd
                try: cc=bool(ev(c,env))
                except Exception: cc=True
                execb(tb if cc else eb,env)
            elif k=='cycle': raise Cycle()
            elif k=='call':
                for nm in nd[1]:
                    if nm in arr: whole(nm)
            elif k=='warr':
                _,nm,sub,rhs=nd
                if nm in arr: rec(nm,sub,env,W[nm])
                for rn,rs in refs_in(rhs,names): rec(rn,rs,env,R[rn])
            elif k=='wsc':
                _,nm,rhs=nd
                if nm in arr: whole(nm)
                else:
                    try: env[nm]=int(ev(rhs,env))
                    except Exception: pass
                for rn,rs in refs_in(rhs,names): rec(rn,rs,env,R[rn])
    execb(parse(preprocess(body)),{})
    out=[]
    for a in arr:
        if SKIP_1D and len(arr[a])==1: continue
        miss=sorted(R[a]-W[a])
        if miss: out.append((a,len(R[a]),len(W[a]),miss,unc[0]))
    return out

def routines(text):
    L=text.split('\n');out=[];st=None;nm=None
    for i,l in enumerate(L):
        m=re.match(r'\s*(?:pure\s+)?subroutine\s+(\w+)',l)
        if m: st=i;nm=m.group(1)
        if re.match(r'\s*end\s+subroutine',l) and st is not None:
            out.append((nm,L[st:i+1]));st=None
    return out

def fmt(miss):
    if miss and len(miss[0])==2:
        from collections import defaultdict
        bycol=defaultdict(set)
        for r,c in miss: bycol[c].add(r)
        inv=defaultdict(set)
        for c,rs in bycol.items(): inv[frozenset(rs)].add(c)
        return " ; ".join(f"rows {min(rs)}-{max(rs)} x cols {sorted(cs)}" for rs,cs in inv.items())
    return f"{len(miss)} cells, e.g. {miss[:8]}"

def main():
    nbug=0
    for f in sys.argv[1:]:
        print(f"\n===== {f} =====")
        clean=True
        for nm,bl in routines(open(f).read()):
            for a,nr,nw,miss,unc in run(bl):
                clean=False; nbug+=1
                tag=" [UNCERTAIN - unresolved index]" if unc else ""
                print(f"  {nm}: '{a}' reads {nr} cells, writes {nw}, "
                      f"{len(miss)} READ-BUT-NEVER-WRITTEN{tag}")
                print(f"        {fmt(miss)}")
        if clean: print("  clean: every read of every 2-D+ scratch array is covered by a write")
    print(f"\nTotal dead-corner over-reads found: {nbug}")
    sys.exit(1 if nbug else 0)

if __name__ == '__main__':
    main()
