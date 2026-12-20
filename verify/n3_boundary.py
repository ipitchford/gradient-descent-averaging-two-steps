"""Exploratory: N=3 schedules placed just above the benchmark boundary along random rays, then search for an improving average."""
import sys, json, time, warnings, argparse
sys.path.insert(0,'.')
import numpy as np
from pepn import score, Hb
from n3_search import search
warnings.filterwarnings('ignore')
ap=argparse.ArgumentParser(); ap.add_argument('--count',type=int); ap.add_argument('--seed',type=int)
ap.add_argument('--target',type=float); ap.add_argument('--out'); a=ap.parse_args()
rng=np.random.default_rng(a.seed); rows=[]; t0=time.time()
def excess(h,met):
    try: return score(list(h),np.eye(4)[3],met)[0]/Hb(sum(h),met)-1
    except Exception: return float('nan')
for i in range(a.count):
    d=rng.uniform(0.3,1.0,3)
    for met in 'AG':
        lo,hi=0.2,6.0                      # scale range; find where excess first exceeds target
        if not excess(hi*d,met)>a.target: rows.append(dict(i=i,d=list(d),metric=met,status='no crossing')); continue
        if excess(lo*d,met)>a.target: rows.append(dict(i=i,d=list(d),metric=met,status='above at low end')); continue
        for _ in range(30):
            mid=(lo+hi)/2
            if excess(mid*d,met)>a.target: hi=mid
            else: lo=mid
        h=list(map(float,hi*d)); wl,st=score(h,np.eye(4)[3],met); H=Hb(sum(h),met)
        v,s=search(h,met,rng,wl)
        rows.append(dict(i=i,h=h,metric=met,H=H,W_last=wl,status=st,excess=wl/H-1,best=v,sigma=list(map(float,s)),gain=1-v/wl))
    print(i,round(time.time()-t0,1),flush=True)
json.dump(dict(args=vars(a),rows=rows,seconds=time.time()-t0),open(a.out,'x'),indent=1)
