import sys as _s, os as _o; _s.path[:0]=[_o.path.join(_o.path.dirname(_o.path.abspath(__file__)),'..',_d) for _d in ('lattice','exact','aztec','limitshape','lozenge')]  # repo path setup
# Layer rule with the exact layer cost d_c lnZ/n (Vandermonde), free-path law, and exact LGV pair rates.
# Writes ../data/lozfig2.json.  Run from this folder.  Exact part: ~20 min (n = 60, 120, 240).
import sys, json, math
sys.argv=['x']; exec(open('rate.py').read().split("cases=")[0])
import numpy as np
def dc_exact(al,be,ga):   # = max_x f(x) - f(0) of the single-dent law, by Vandermonde
    return ga*np.log(ga)+(al+be+ga)*np.log(al+be+ga)-(be+ga)*np.log(be+ga)-(ga+al)*np.log(ga+al)
def da_exact(al,be,ga): return dc_exact(be,ga,al)
def db_exact(al,be,ga): return dc_exact(ga,al,be)
Hf=lambda x: float(H(mp.mpf(x)))
freepath=lambda k,l: (k+l)*Hf(k/(k+l))
def exact_rate(h,k,l):
    vals=[]
    for n in (60,120,240):
        a,b,c=int(h[0]*n),int(h[1]*n),int(h[2]*n); kk=int(k*n)+1; ll=int(l*n)+1
        vals.append((math.log(lgvW(a,b,c,kk,ll))-math.log(lgvZ(a,b,c)))/n)
    ns=np.array([60,120,240.]); A=np.stack([np.ones(3),np.log(ns)/ns,1/ns],1)
    return float(np.linalg.solve(A,np.array(vals))[0]), vals
out={'layer':[],'points':[],'diagonal':{}}
for h in [(1,1,1),(1,1.5,0.75),(1.4,0.8,1),(1,2,1.5),(2,1,1.5),(1.5,1,2),(0.6,1.4,1)]:
    out['layer'].append(dict(hex=h,dc=dc_exact(*h),da=da_exact(*h),db=db_exact(*h)))
jobs=[((1,1,1),[(0.1,0.1),(0.2,0.2),(0.1,0.3),(0.3,0.3)]),((1,1.5,0.75),[(0.1,0.1),(0.15,0.3),(0.3,0.6)]),((1.4,0.8,1),[(0.3,0.15),(0.6,0.4)]),
      ((1,2,1.5),[(0.1,0.1),(0.1,0.3),(0.3,0.3)]),((0.6,1.4,1),[(0.1,0.1),(0.1,0.3)])]
for h,pts in jobs:
    cc=dc_exact(*h)
    for k,l in pts:
        p1,pm,tb=predict(*h,k,l,cc); ex,vals=exact_rate(h,k,l)
        out['points'].append(dict(hex=h,k=k,l=l,tau1=p1,rule=pm,tau=tb,free=freepath(k,l),exact=ex,vals=vals)); print(out['points'][-1],flush=True)
L=json.load(open('../data/lozfig.json'))     # exact diagonal data (n = 60,120,240) from lozfig.py
for key,d in L.items():
    h=tuple(float(x) for x in key.split(',')); cc=dc_exact(*h); rows=[]
    for r in d['rows']:
        p1,pm,tb=predict(*h,r['kap'],r['kap'],cc); rows.append(dict(kap=r['kap'],tau1=p1,rule=pm,tau=tb,free=freepath(r['kap'],r['kap']),extrap=r['extrap']))
    out['diagonal'][key]=rows
json.dump(out,open('../data/lozfig2.json','w'),indent=1)
