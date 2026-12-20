"""Numerical PEP for N gradient steps and a reported average (independent re-implementation)."""
import os
for k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np, cvxpy as cp

def score(h,sig,metric,want_dual=False):
    """sup of 2f(z) (metric A) or ||grad f(z)||^2 (metric G), L=R=1, z=sum sig_j x_j."""
    N=len(h); n=N+2           # basis: x0, g0..g_{N-1}, gz
    E=np.eye(n); X=[E[0]]; Gs=[E[1+i] for i in range(N)]
    for i in range(N): X.append(X[-1]-h[i]*Gs[i])
    z=sum(s*x for s,x in zip(sig,X))
    sites=[(np.zeros(n),np.zeros(n))]+list(zip(X[:N],Gs))+[(z,E[N+1])]
    M=cp.Variable((n,n),PSD=True); F=cp.Variable(len(sites))
    q=lambda u,v: cp.sum(cp.multiply(M,np.outer(u,v)))
    cons=[F[0]==0,M[0,0]<=1]
    for i,(xi,gi) in enumerate(sites):
        for j,(xj,gj) in enumerate(sites):
            if i!=j: cons.append(F[i]>=F[j]+q(gj,xi-xj)+0.5*q(gi-gj,gi-gj))
    obj=2*F[-1] if metric=='A' else M[N+1,N+1]
    pr=cp.Problem(cp.Maximize(obj),cons)
    pr.solve(solver=cp.CLARABEL,max_threads=1,tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10)
    if pr.status not in ('optimal','optimal_inaccurate'): raise ArithmeticError(pr.status)
    return float(pr.value),pr.status

def Hb(s,metric): return 1/(1+2*s) if metric=='A' else 1/(1+s)**2
