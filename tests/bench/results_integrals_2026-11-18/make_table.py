"""Summarise the outputs of run.sh: shell quartets, screening, integral and SCF
times, ns per computed quartet and store size. Usage: python3 make_table.py [dir]"""
import re, sys, os
D=sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
def tsec(line):
    m=re.search(r'(\d+) min\s+([\d.]+) sec', line); return int(m.group(1))*60+float(m.group(2))
def parse(f):
    d={'cls':0,'scr':0}
    rows=[]
    for l in open(f):
        if 'Total contracted shell pairs:' in l: d['pairs_all']=int(l.split()[-1])
        elif 'Significant shell pairs after screening:' in l: d['pairs']=int(l.split()[-1])
        elif re.match(r'^\([spdl]{2}\|[spdl]{2}\)\s+\d', l):
            t=l.split(); d['cls']+=int(t[1]); d['scr']+=int(t[3]); rows.append((t[0],int(t[3])))
        elif 'Two-electron integrals (in-core' in l: d['tint']=tsec(l)
        elif 'Total wall time' in l: d['ttot']=tsec(l)
        elif 'Contracted BFs:' in l: d['nbf']=int(l.split()[-1])
        elif 'Packed in-core integral store' in l or 'would need' in l:
            d['gib']=float(re.search(r'([\d.]+) GiB', l).group(1))
        elif 'SCF Converged' in l: d['conv']=True
    # Outputs written before the cmpt2e.f90 fix print the (sd|dl) row as a second
    # "(sd|dd)", and their (sd|pp) screened count also holds the (sd|sl) one
    # (nschw not reset): remove the double count.
    labels=[r[0] for r in rows]
    if labels.count('(sd|dd)') == 2:
        d['scr'] -= dict(rows)['(sd|sl)']
    d['tot']=d['pairs_all']*(d['pairs_all']+1)//2
    d['comp']=d['cls']-d['scr']+d['pairs']
    return d
rows=[]
for m,lab in [('isopropanol','Isopropanol'),('anisole','Anisole'),('camphor','Camphor'),('cholesterol','Cholesterol')]:
    for b,bl in [('631Gdp','6-31G(d,p)'),('DEF2SVP','def2-SVP')]:
        f1=f'{D}/{m}_{b}_1.out'; f6=f'{D}/{m}_{b}_6.out'
        if not (os.path.exists(f1) and os.path.exists(f6)): continue
        a=parse(f1); c=parse(f6)
        rows.append((lab,bl,a['nbf'],a['tot'],100*(1-a['comp']/a['tot']),a['comp'],a['tint'],c['tint'],
                     1e9*a['tint']/a['comp'], a['gib'], a.get('ttot') if m!='cholesterol' else None, c.get('ttot') if m!='cholesterol' else None))
for r in rows:
    print(f"{r[0]:12s} {r[1]:11s} nbf {r[2]:4d}  quartets {r[3]:.3e}  screened {r[4]:5.1f}%  computed {r[5]:.3e}  "
          f"int {r[6]:7.2f}/{r[7]:6.2f} s  {r[8]:6.0f} ns/q  store {r[9]:8.3f} GiB  SCF {r[10]}/{r[11]}")
