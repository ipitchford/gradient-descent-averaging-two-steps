"""Exploratory: optimal average versus best shortened schedule (q0<=a, q1<=b) at the paper's examples."""
import sys, json, warnings
sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
from pepn import score
warnings.filterwarnings('ignore')
def W(h,s,met):
    try: return score(h,s,met)[0]
    except Exception: return float('inf')
out=[]
for met,a,b,cert in [('A',1.8,1.2,[4/156,5/156,147/156]),('G',1.8,1.2,[4/36,5/36,27/36]),
                     ('A',1.8,1.5,[4/249,5/249,240/249]),('G',1.8,2**.5,[4/72,5/72,63/72])]:
    h=[a,b]; last=W(h,[0,0,1],met); certv=W(h,cert,met)
    def obj(y):
        p=np.abs(y)
        return 10+p.sum() if p.sum()>=1 else W(h,np.append(p,1-p.sum()),met)
    best=minimize(obj,np.array(cert[:2]),method='Nelder-Mead',options=dict(maxfev=400,xatol=1e-7,fatol=1e-10))
    p=np.abs(best.x); sig=list(np.append(p,1-p.sum()))
    grid=[(W([q0,q1],[0,0,1],met),q0,q1) for q0 in np.linspace(0.05,a,36) for q1 in np.linspace(0.05,b,36)]
    g=min(grid)
    loc=minimize(lambda q: W([min(max(q[0],1e-3),a),min(max(q[1],1e-3),b)],[0,0,1],met) if (0<q[0]<=a and 0<q[1]<=b) else 10,
                 np.array(g[1:]),method='Nelder-Mead',options=dict(maxfev=300,xatol=1e-7,fatol=1e-10))
    row=dict(metric=met,a=a,b=b,last=last,certified_weights=cert,certified_value=certv,
             best_average=float(best.fun),best_sigma=[float(x) for x in sig],
             best_shortened=float(min(g[0],loc.fun)),best_q=[float(x) for x in (loc.x if loc.fun<g[0] else g[1:])])
    print(row,flush=True); out.append(row)
json.dump(out,open('retune.json','x'),indent=1)
