"""Numerical performance estimation for two gradient evaluations and a reported point."""
import os
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','RAYON_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import cvxpy as cp

class OutputPEP:
    def __init__(self,metric):
        self.metric=metric
        x,g,h,k=np.eye(4)
        self.gram=W=cp.Variable((4,4),PSD=True)
        self.values=F=cp.Variable(3)
        self.step=a=cp.Parameter()
        self.u=u=cp.Parameter()
        self.v=v=cp.Parameter()
        X=[x,x-a*g,x-u*g-v*h,np.zeros(4)]
        G=[g,h,k,np.zeros(4)]
        f=[*F,0.]
        self.ineq=ineq={}
        for i in range(4):
            for j in range(4):
                if i==j: continue
                d=G[i]-G[j]
                ineq[i,j]=f[i]-f[j]>=G[j]@W@(X[i]-X[j])+0.5*d@W@d
        obj=2*f[2] if metric=='A' else W[3,3]
        self.problem=cp.Problem(cp.Maximize(obj),[W[0,0]<=1,*ineq.values()])
    def solve(self,a,b,r=0.,s=0.):
        self.step.value=float(a)
        self.u.value=float(a*(1-r))
        self.v.value=float(b*(1-r-s))
        val=self.problem.solve(solver='CLARABEL',max_threads=1,tol_gap_abs=2e-10,tol_gap_rel=2e-10,tol_feas=2e-10, warm_start=False)
        if self.problem.status not in ('optimal','optimal_inaccurate') or not np.isfinite(val):
            raise ArithmeticError(self.problem.status)
        return float(val)
    def show(self):
        print(self.problem.status,np.linalg.eigvalsh(self.gram.value))
        print(np.round(self.gram.value,6),self.values.value)
        print({ij:round(float(c.dual_value),6) for ij,c in self.ineq.items() if c.dual_value>1e-5})
def scalar(metric,a,b):
    C=lambda t:1/(1+2*t) if metric=='A' else 1/(1+t)**2
    return dict(H=C(a+b),Q=((a-1)*(b-1))**2,M=((b-1)/(a+1))**2,m=(a-1)**2*C(b))

if __name__=='__main__':
    for metric in 'AG':
        pep=OutputPEP(metric)
        for a,b in [(1.8,1.2),(.2,1.8),(1.2,1.5),(1.6,1.5),(2,1),(3,1.4),(3,.2),(1,3),(.1,4),(2.2,2.2),(1.4,1.6),(1.5,1.45),(1.44,1.5),(1.25,1.7),(1.6,1.25)]:
            y=pep.solve(a,b)
            d=scalar(metric,a,b)
            print(metric,a,b,round(y,7),max(d,key=d.get),round(max(d.values()),7))
            if abs(y-max(d.values()))>1e-5:pep.show()
