"""Re-solve the boundary-ray improvements with default Clarabel tolerances and with SCS at tight tolerance."""
import json, sys, warnings
sys.path.insert(0,'.')
import numpy as np, cvxpy as cp
import pepn
warnings.filterwarnings('ignore')
def solve(h,sig,met,solver):
    N=len(h); n=N+2; E=np.eye(n); X=[E[0]]; Gs=[E[1+i] for i in range(N)]
    for i in range(N): X.append(X[-1]-h[i]*Gs[i])
    z=sum(s*x for s,x in zip(sig,X)); sites=[(np.zeros(n),np.zeros(n))]+list(zip(X[:N],Gs))+[(z,E[N+1])]
    M=cp.Variable((n,n),PSD=True); F=cp.Variable(len(sites)); q=lambda u,v: cp.sum(cp.multiply(M,np.outer(u,v)))
    cons=[F[0]==0,M[0,0]<=1]+[F[i]>=F[j]+q(gj,xi-xj)+0.5*q(gi-gj,gi-gj) for i,(xi,gi) in enumerate(sites) for j,(xj,gj) in enumerate(sites) if i!=j]
    pr=cp.Problem(cp.Maximize(2*F[-1] if met=='A' else M[N+1,N+1]),cons)
    if solver=='SCS': pr.solve(solver=cp.SCS,eps=1e-9,max_iters=200000)
    else: pr.solve(solver=cp.CLARABEL,max_threads=1)
    return float(pr.value),pr.status
out=[]
for r in json.load(open(sys.argv[1]))['rows']:
    if 'gain' not in r: continue
    row=dict(h=r['h'],metric=r['metric'],sigma=r['sigma'])
    for sv in ('CLARABEL','SCS'):
        wl,s1=solve(r['h'],[0,0,0,1],r['metric'],sv); wb,s2=solve(r['h'],r['sigma'],r['metric'],sv)
        row[sv]=dict(last=wl,avg=wb,status=[s1,s2],gain=1-wb/wl)
    out.append(row)
json.dump(out,open(sys.argv[2],'x'),indent=1)
for sv in ('CLARABEL','SCS'):
    g=[r[sv]['gain'] for r in out]; print(sv,len(g),'min gain',min(g),'all positive',all(x>0 for x in g))
