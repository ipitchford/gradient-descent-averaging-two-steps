"""Numerical search: does some average beat the last iterate? Exploratory only (no proof)."""
import sys, json, time, warnings, argparse
sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
from pepn import score, Hb
warnings.filterwarnings('ignore')

def W(h,sig,met):
    try: return score(h,sig,met)[0]
    except Exception: return float('inf')

def search(h,met,rng,w_last):
    N=len(h); best=(w_last,np.eye(N+1)[N])
    cands=[]
    for j in range(N):                       # edges toward each earlier iterate
        for t in (0.02,0.1,0.3,0.6):
            s=np.zeros(N+1); s[N]=1-t; s[j]=t; cands.append(s)
    for _ in range(24):                      # random interior directions
        d=rng.dirichlet(np.ones(N)); t=rng.choice([0.01,0.05,0.15,0.4])
        s=np.zeros(N+1); s[:N]=t*d; s[N]=1-t; cands.append(s)
    for s in cands:
        v=W(h,s,met)
        if v<best[0]: best=(v,s)
    def obj(y):
        p=np.abs(y)
        if p.sum()>=1: return 10+p.sum()
        s=np.append(p,1-p.sum()); return W(h,s,met)
    y0=best[1][:N]+1e-3
    r=minimize(obj,y0,method='Nelder-Mead',options=dict(maxfev=150,xatol=1e-6,fatol=1e-9))
    if r.fun<best[0]:
        p=np.abs(r.x); best=(r.fun,np.append(p,1-p.sum()))
    return best

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--N',type=int); ap.add_argument('--count',type=int)
    ap.add_argument('--lo',type=float); ap.add_argument('--hi',type=float); ap.add_argument('--seed',type=int)
    ap.add_argument('--out'); ap.add_argument('--near',type=float,default=0.0); a=ap.parse_args()
    rng=np.random.default_rng(a.seed); rows=[]; t0=time.time()
    for i in range(a.count):
        h=list(map(float,rng.uniform(a.lo,a.hi,a.N)))
        for met in 'AG':
            H=Hb(sum(h),met)
            try: wl,st=score(h,np.eye(a.N+1)[a.N],met)
            except Exception: rows.append(dict(i=i,h=h,metric=met,status='failed')); continue
            row=dict(i=i,h=h,metric=met,H=H,W_last=wl,status=st,excess=wl/H-1)
            if a.near and not (1e-5<wl/H-1<a.near):
                continue
            if wl/H-1>1e-5:
                v,s=search(h,met,rng,wl); row.update(best=v,sigma=list(map(float,s)),gain=1-v/wl)
            rows.append(row)
        if i%10==0: print(i,round(time.time()-t0,1),flush=True)
    json.dump(dict(args=vars(a),rows=rows,seconds=time.time()-t0),open(a.out,'x'),indent=1)
