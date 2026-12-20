"""Two-step classification and constructive exact witnesses, in units 2A or G^2.
CLI accepts positive rational steps and the alias sqrt2. No numerical solver.
"""
import argparse
from itertools import combinations
from sympy import Rational as R, S, sqrt, radsimp, expand, eye

ROOT = sqrt(2)
ONE = S.One
ZERO = S.Zero
STAR = 3

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def canonical(expr):
    return expand(radsimp(expr)) if expr.has(ROOT) else expand(expr)

def sign(expr):
    """Order in Q(sqrt(2)) by an exact comparison of rational squares."""
    z = canonical(expr)
    t = z.coeff(ROOT)
    q = z-t*ROOT
    require(q.is_Rational and t.is_Rational, 'outside supported field')
    if t == 0 or t*q >= 0:
        return 1 if q+t > 0 else (-1 if q+t < 0 else 0)
    return (1 if q > 0 else -1)*(1 if q*q > 2*t*t else -1)

def hi(x,y):
    return x if sign(x-y)>=0 else y

def lo(x,y):
    return x if sign(x-y)<=0 else y

def cutoff(metric):
    require(metric in ('A','G'),'metric')
    return R(3,2) if metric=='A' else ROOT

def benchmark(metric,s):
    return 1/(1+2*s) if metric=='A' else 1/(1+s)**2

def flows(metric,l,n,r,h,d=None):
    W={(0,1):l,(0,2):n,(1,2):r,(1,0):h}
    if metric=='A':
        W.update({(3,0):l+n-h,(3,1):r+h-l,(3,2):1-n-r})
    else:
        d0,d1,d2=d
        W.update({(3,0):d0,(3,1):d1,(3,2):d2,
                  (2,0):l+n-h-d0,(2,1):r+h-l-d1,(2,3):sum(d)})
    return W

def slow(metric,a,b,cell=None):
    s=a+b
    T=1+s
    w=b-1
    c=a-1
    H=benchmark(metric,s)
    if metric=='A':
        rho=(a+2*b)/(2*s)
        beta=s/(a+2*b)
        L=a/(2*s)
        R0=R(1,2)
    else:
        rho=b/s
        beta=s/(b*T)
        L=a/(s*T)
        R0=1/(1+b)
    if cell is None:
        if sign(beta-w)>=0:
            cell='w' if sign(w-R0)>=0 else 'R'
        else:
            cell='H' if sign(a*a-2)<=0 else 'Z'
    require(cell in ('w','R','H','Z'),'cell')
    r={'w':w,'R':R0,'H':beta,'Z':beta}[cell]
    h={'w':ZERO,'R':ZERO,'H':H,'Z':-b*c*(beta-w)/a+(H-c*c*w*w)/(a*a)}[cell]
    n=rho*(beta-r)
    return H, flows(metric,L+rho*h-n,n,r,h,(a*H,b*H,H))

def mixed(metric,a,b,eps=ZERO,active=None):
    s=a+b
    c=a-1
    D=1+b
    t=c*c*benchmark(metric,b)
    if metric=='A':
        N=c*a/(a+2*b)
        return t, flows('A',N/2,N/2,R(1,2),ZERO)
    N=c*a/(s*D)
    lam0=(a*t-N)/c
    lam=hi(ZERO,lam0) if active is None else (lam0 if active else ZERO)
    d=(a*t-c*lam,b*(t-lam),t-lam)
    return t*(1-eps/10),flows('G',N*b/D,N/D,1/D-eps/(b*D**2),ZERO,d)

def gram_residual(metric,a,b,weights,t,W):
    # Original smooth interpolation basis (x0,g0,g1,gradient at output).
    x,g,j,k=eye(4).columnspace()
    x1=x-a*g
    x2=x1-b*j
    z=weights[0]*x+weights[1]*x1+weights[2]*x2
    zero=0*x
    X=[x,x1,z,zero]
    G=[g,j,k,zero]
    residual=t*x*x.T
    balance=[ZERO,ZERO,ZERO]
    if metric=='G':
        residual-=k*k.T
    else:
        balance[2]=-ONE
    for (i,p),mult in W.items():
        require(sign(mult)>=0,'negative multiplier')
        if i!=STAR:
            balance[i]-=mult
        if p!=STAR:
            balance[p]+=mult
        diff=X[i]-X[p]
        dg=G[i]-G[p]
        residual+=mult*(diff*G[p].T+G[p]*diff.T+dg*dg.T)
    require(all(sign(x)==0 for x in balance),'unbalanced values')
    return residual.applyfunc(canonical)

def positive(M,strict=False):
    for size in range(1,M.rows+1):
        for idx in ([tuple(range(size))] if strict else combinations(range(M.rows),size)):
            if sign(M.extract(idx,idx).det(method='berkowitz'))<int(strict):
                return False
    return True

def witness(metric,a,b):
    a,b=S(a),S(b)
    require(sign(a)>0 and sign(b)>0,'steps must be positive')
    B=cutoff(metric)
    c=a-1
    H=benchmark(metric,a+b)
    m=c*c*benchmark(metric,b)
    P=hi(c,1/(1+a))**2
    fast=P*(b-1)**2
    lower=hi(H,hi(m,fast))
    last=(ZERO,ZERO,ONE)
    def finish(case,weights,t,W=None,base_b=None):
        require(sign(sum(weights)-1)==0 and min(sign(z) for z in weights)>=0,'simplex')
        require(sign(lower-t)==(0 if case=='no gain' else 1),'comparison')
        if W is not None:
            if base_b is None:
                M=gram_residual(metric,a,b,weights,t,W)
            else:
                M=gram_residual(metric,a,base_b,last,c*c*benchmark(metric,base_b),W)
            require(positive(M),'residual not PSD')
        return dict(case=case,lower=canonical(lower),upper=canonical(t),weights=tuple(map(canonical,weights)),dual=W)
    if sign(a-2)>0:
        return finish('one step',(1-B/a,B/a,ZERO),benchmark(metric,B))
    if sign(lower-H)==0:
        return finish('no gain',last,*slow(metric,a,b))
    if sign(b-B)>0:
        if sign(fast-benchmark(metric,a+B))>0:
            q=B
        else:
            p=(1/fast-1)/2-a if metric=='A' else 1/((b-1)*hi(c,1/(1+a)))-1-a
            q=p+lo((b-p)/2,(fast-P*(p-1)**2)/(4+4*P*(b-1)))
        q=canonical(q)
        t,W=(mixed if sign(c*c*benchmark(metric,q)-benchmark(metric,a+q))>0 else slow)(metric,a,q)
        return finish('shorten second',(ZERO,1-q/b,q/b),t,W)
    if metric=='A':
        slack=a*(2*a*a+2*a*b-3*a-4*b)/(a+2*b)**2
        eps=slack/(1+slack)
        t,W=mixed(metric,a,b)
        return finish('mix with unit step via convexity',(eps*c/a,eps/a,1-eps),(1-eps)*t,W,b)
    eps=R(1,2)
    while True:
        t,W=mixed('G',a,b,eps)
        W={k:canonical(v) for k,v in W.items()}
        weights=(eps*c/a,eps/a,1-eps)
        if min(sign(q) for q in W.values())>=0 and positive(gram_residual(metric,a,b,weights,t,W),True):
            return finish('mix with unit step via interpolation',weights,t,W)
        eps/=2

def parse(s):
    return ROOT if s=='sqrt2' else R(s)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('metric',choices=['A','G'])
    parser.add_argument('a',type=parse)
    parser.add_argument('b',type=parse)
    args=parser.parse_args()
    for key,value in witness(args.metric,args.a,args.b).items():
        print(key,value)
