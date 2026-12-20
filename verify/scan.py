"""Deterministic simplex mesh and local refinement. No solver result is a proof."""
from pep import OutputPEP, np, cp
import scipy.optimize as so
import json, collections, warnings
warnings.filterwarnings("ignore",message="Solution may be inaccurate.*")

def lifted(a,b,r,s,metric):
    # Include even the unused gradient at x2, in addition to the output.
    x,g,h,j,k=np.eye(5)
    W=cp.Variable((5,5),PSD=True)
    F=cp.Variable(4)
    X=[x,x-a*g,x-a*g-b*h,x-a*(1-r)*g-b*(1-r-s)*h,np.zeros(5)]
    G=[g,h,j,k,np.zeros(5)]
    f=[*F,0.]
    constraints=[W[0,0]<=1]
    for i in range(5):
        for l in range(5):
            if i!=l:
                d=G[i]-G[l]
                constraints.append(f[i]-f[l]>=G[l]@W@(X[i]-X[l])+0.5*d@W@d)
    problem=cp.Problem(cp.Maximize(2*f[3] if metric=='A' else W[4,4]),constraints)
    val=problem.solve(solver='CLARABEL',max_threads=1,tol_gap_abs=1.e-9,tol_gap_rel=1.e-9,tol_feas=1.e-9)
    return [val,problem.status]

def search(p,a,b,den=16):
    results={}
    statuses=collections.Counter()
    def at(r,s):
        r,s=float(r),float(s)
        if (r,s) not in results:
            results[r,s]=p.solve(a,b,r,s)
            statuses[p.problem.status]+=1
        return results[r,s]
    for i in range(den+1):
        for j in range(den-i+1):
            at(i/den,j/den)
    seeds=sorted(results,key=results.get)[:3]
    # Optimize over the entire triangle by the surjection (r,t)->(r,(1-r)t).
    for r,s in seeds:
        so.minimize(lambda v:at(v[0],(1-v[0])*v[1]),[r,s/(1-r) if r<1 else 0],
                    method='Nelder-Mead',bounds=[(0.,1.)]*2,
                    options=dict(xatol=1e-6,fatol=1e-8,maxiter=100))
    for k in [0,1]:
        for i in range(1,den):
            at(i/den if k==0 else 0,i/den if k==1 else 0)
        so.minimize_scalar(lambda t:at(t,0) if k==0 else at(0,t),
                           bounds=(0,1),method='bounded',options=dict(xatol=1e-6))
    r,s=min(results,key=results.get)
    edge0=min(value for (i,j),value in results.items() if j==0)
    edge1=min(value for (i,j),value in results.items() if i==0)
    end=at(0,0)
    best=at(r,s)
    check=lifted(a,b,r,s,p.metric)
    if abs(check[0]-best)>1e-5:raise ArithmeticError('inconsistent output PEP')
    return dict(metric=p.metric,a=a,b=b,last=end,edge_to_x0=edge0,edge_to_x1=edge1,
                best=best,weights=[r,s,1-r-s],statuses=dict(statuses),with_x2=check)

if __name__=='__main__':
    rows=[]
    for name in 'AG':
        pep=OutputPEP(name)
        for a,b in [(1.8,1.2),(1.2,1.8),(1.,1.),(1.5,1.5),(1.8,1.5),(1.8,2**.5),(2.,1.),(2.4,.4),(.6,2.8),(2.4,3.)]:
            row=search(pep,a,b)
            print(name,a,b,*[round(row[k],7) for k in ('last','edge_to_x0','edge_to_x1','best')],np.round(row['weights'],6),flush=True)
            rows.append(row)
    print('Results in units of 2A, G squared')
    open('simplex-local.json','w').write(json.dumps(rows,indent=2)+'\n')
