"""Optional numerical check. No exact certificate depends on these solves."""
import os
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS',
            'MKL_NUM_THREADS','RAYON_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import argparse
from collections import Counter
import json
import platform
from pathlib import Path
import warnings
import numpy as np
import cvxpy as cp
import clarabel

SEED=3
TOL=1e-6
NEAR=1e-3

def pep(h,sig,metric):
    N=len(h); n=2+N+1  # x0, g0..gN, gz
    I=np.eye(n); x=[I[0]]; g=[I[1+i] for i in range(N+1)]; gz=I[N+2]
    for i in range(N): x.append(x[-1]-h[i]*g[i])
    z=sum(s*xi for s,xi in zip(sig,x))
    P=[(np.zeros(n),np.zeros(n))]+list(zip(x,g))+[(z,gz)]
    M=cp.Variable((n,n),PSD=True); F=cp.Variable(len(P))
    q=lambda u,v: cp.sum(cp.multiply(M,np.outer(u,v)))
    c=[F[0]==0,q(x[0],x[0])<=1]
    for i,(xi,gi) in enumerate(P):
        for j,(xj,gj) in enumerate(P):
            if i!=j: c.append(F[i]>=F[j]+q(gj,xi-xj)+0.5*q(gi-gj,gi-gj))
    obj=2*F[-1] if metric=='A' else q(gz,gz)
    pr=cp.Problem(cp.Maximize(obj),c)
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL,max_threads=1)
    if pr.status not in ('optimal','optimal_inaccurate') or not np.isfinite(pr.value):
        raise ArithmeticError((h,sig,metric,pr.status,pr.value))
    return dict(a=h[0],b=h[1],weights=sig,metric=metric,value=float(pr.value),
                status=pr.status,warnings=[str(item.message) for item in notices])

def run():
    rng=np.random.default_rng(SEED)
    rows=[]
    examples=[]
    for metric,b,weights in [('A',6/5,[4/156,5/156,147/156]),
                             ('G',6/5,[4/36,5/36,27/36]),
                             ('A',3/2,[4/249,5/249,240/249]),
                             ('G',np.sqrt(2),[4/72,5/72,63/72])]:
        for sig in ([0,0,1],weights):
            examples.append(pep([9/5,b],sig,metric))
    for i in range(200):
        a,b=map(float,rng.uniform(0.2,3.0,2))
        for met in 'AG':
            row=pep([a,b],[0,0,1],met)
            Hf=(lambda u:1/(1+2*u)) if met=='A' else (lambda u:1/(1+u)**2)
            H=Hf(a+b)
            K=max((a-1)**2*(b-1)**2,(b-1)**2/(1+a)**2,(a-1)**2*Hf(b))
            ex=row['value']/H-1
            if abs(ex)<TOL and abs(K/H-1)<NEAR:
                label='ambiguous'
            elif (ex>TOL)==(K>H):
                label='agree'
            else:
                label='disagree'
            row.update(index=i,H=H,K=K,excess=ex,decision=label)
            rows.append(row)
    info=dict(python=platform.python_version(),numpy=np.__version__,cvxpy=cp.__version__,
              clarabel=clarabel.__version__,threads=1,seed=SEED,tolerance=TOL,near=NEAR,
              generator='default_rng / PCG64, uniform(0.2,3.0,2), 200 pairs')
    return dict(info=info,examples=examples,random=rows)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('random-local.json'))
    path=parser.parse_args().out
    if path.exists():
        raise FileExistsError(path)
    data=run()
    with path.open('x') as stream:
        json.dump(data,stream,indent=2,allow_nan=False)
        stream.write('\n')
    for section in ['examples','random']:
        print(section,Counter(r['status'] for r in data[section]))
    print(Counter(r['decision'] for r in data['random']))
