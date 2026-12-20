"""Exact algebra in the paper and separate original-basis certificate replays.
Failure raises an exception and exits nonzero, including under Python -O.
"""
import argparse
import sympy as sp
from certificate import (witness, sign, flows, gram_residual, positive, parse, ROOT,
                         require, cutoff, benchmark)
a,b,x,u,v,y,l,n,r,h,t,d0,d1,d2,lam,q,e=sp.symbols(
    'a b x u v y l n r h t d0 d1 d2 lam q e')
s=a+b
T=1+s
c=a-1
w=b-1
D=1+b
C=1+a
Q=c**2*w**2
M=w**2/C**2
sigma=-b*c/a
g=x-u
j=x-a*g-v
z=x-a*g-b*j
count=0

def eq(name,lhs,rhs=0):
    global count
    diff=sp.expand(sp.fraction(sp.together(lhs-rhs))[0])
    if diff!=0:
        raise ArithmeticError(name+' failed: '+str(sp.factor(diff)))
    count+=1

def raw(A,zout,weights,rate):
    # No displacement-variable interpolation assumed. Start from the descent inequality.
    X=[x,x-a*g,zout,0]
    G=[g,j,zout-y,0]
    f=[*sp.symbols('f0 f1 f2'),0]
    out=rate*x**2-(2*f[2] if A else G[2]**2)
    for (i,p),val in weights.items():
        out-=val*(2*(f[i]-f[p]-G[p]*(X[i]-X[p]))-(G[i]-G[p])**2)
    return out

def reduced(A):
    return t*x*x-z*z-2*((l+n)*u-h*v)*(g-j)-2*(n*u+r*v)*(j-z)-A*(n*u+r*v)**2

def interpolation(A):
    metric='A' if A else 'G'
    W=flows(metric,l,n,r,h,(d0,d1,d2))
    P=reduced(A)
    if A:
        expected=P+(y-n*u-r*v)**2
    else:
        expected=P.subs({x:x-y,u:u-y,v:v-y})+t*y*y+2*y*(t*(x-y)-d0*g-d1*j-d2*(z-y))
    eq(metric+' original residual',raw(A,z,W,t),expected)
    # One step with coincident first and output update encoded separately.
    b1=cutoff(metric)
    k=x-a*g
    R=sp.Rational(1,2) if A else 1/C
    H=benchmark(metric,a)
    W=flows(metric,0,R,0,0,(a*H,0,H))
    S=raw(A,k,W,H)
    expected=((3-2*a)*(u-2*a*x/(1+2*a))**2/4*(1+2*a)+(y-u/2)**2 if A
              else (2-a*a)*(u-y-a*(x-y)/C)**2+H*y*y)
    eq(metric+' one step',S,expected)
    eq(metric+' cutoff',H.subs(a,b1),(b1-1)**2)

def slow(A):
    H=benchmark('A' if A else 'G',s)
    m=c*c*benchmark('A' if A else 'G',b)
    U=2*s if A else s
    V=a+2*b if A else b
    X=1+U
    rho=V/U
    L=a/U if A else a/(s*T)
    beta=s/V if A else s/(b*T)
    R=sp.Rational(1,2) if A else 1/D
    delta=(H-Q)/a**2
    Y=beta-w
    f=lambda rr:2*D*rr-b*b-A*rr*rr
    def det(rr,hh):
        return delta*(f(rr)+2*hh)-(sigma*(rr-w)-hh)**2
    # Congruence in the basis (X,U,V), (0,1,rho), (0,0,1).
    B=sp.Matrix([[X,0,0],[U,1,0],[V,rho,1]])
    W=sp.hessian(reduced(A),(x,u,v))/2
    nn=rho*(beta-r)
    W=W.subs({t:H,n:nn,l:L+rho*h-nn})
    target=sp.Matrix([[0,0,0],[0,delta*(a*X/U)**2,(sigma*(r-w)-h)*a*X/U],
                      [0,(sigma*(r-w)-h)*a*X/U,f(r)+2*h]])
    diff=B.T*W*B-target
    for i in range(3):
        for p in range(i+1):
            eq('slow congruence',diff[i,p])
    eq('slow determinant r=R',det(R,0),f(R)*(H-m)/a**2)
    eq('slow diagonal R',f(R),(3-2*b)*(1+2*b)/4 if A else 2-b*b)
    eq('slow diagonal w',f(w),2*b-3 if A else b*b-2)
    F=C*U/(a*V)
    sh=sigma*Y
    eq('slow determinant small a',det(beta,H),F**2*(2-a*a)*H*(H-M))
    eq('slow determinant large a',f(beta)+2*sh+delta,F**2*(H-M))
    eq('slow h upper',H-sh-delta,c*C*F/a*(H-M))
    eq('beta margin',beta-R,a/(2*V) if A else a/(b*D*T))
    eq('flow n margin',L-rho*(beta-R),L*(1-R) if A else L*b/D)
    if A:
        eq('flow 0',L,1-rho)
        eq('comparison M',H-M,s*(a+3*b-2*b*b)/(C*C*(1+2*s)))
        eq('comparison m',H-m,a*(3*a+4*b-2*a*a-2*a*b)/((1+2*b)*(1+2*s)))
    else:
        eq('flow 0',L-a*H,(1-rho)*H)
        eq('flow 1',R-L-b*H,(a**3+2*a*a*b+a*a+a*b*b+a*b+b*b+b)/(s*D*T*T))
        eq('comparison M',H-M,b*s*(2*a+2-a*b-b*b)/(C*C*T*T))
        eq('comparison m',H-m,a*s*(2*D-a*s)/(D*D*T*T))
    eq('quadratic versus M',Q-M,a*a*(a*a-2)*w*w/C**2)
    eq('quadratic versus m',Q-m,c*c*b*b*((2*b-3)/(1+2*b) if A else (b*b-2)/D**2))

def mixed(A):
    H=benchmark('A' if A else 'G',s)
    m=c*c*benchmark('A' if A else 'G',b)
    if A:
        V=a+2*b
        N=c*a/V
        R=sp.Rational(1,2)
        L=a*(2*a*a+2*a*b-3*a-4*b)/V**2
        E=(3-2*b)*(1+2*b)/4
        lin=v-a*(V-1)/V*u+2*b*c/(1+2*b)*x
        eq('gap margin',L,(1+2*b)*(1+2*s)*(m-H)/V**2)
        eq('gap contraction',1-L/(1+L),1/(1+L))
    else:
        N=c*a/(s*D)
        R=1/D
        L=T*T*(m-H)/s**2
        E=2-b*b
        lin=v-a*b/D*u+b*c/D*x
        lam0=(a*m-N)/c
        eq('lambda',lam0,a*(c*s-D)/(s*D**2))
        eq('nonnegative d2',m-lam0,(a*(2-a)+b)/(s*D**2))
        eq('room for reverse flow',R-N*b/D-b*(m-lam0),1/D**2)
        eq('Schur margin',L-lam0**2/m,a*(c*s-D+c**2)/(c**2*s**2*D))
        eq('coupling',m*x-(a*m-c*lam)*g-b*(m-lam)*j-(m-lam)*z,lam*u)
    P=reduced(A).subs({l:N*(1-R),n:N*R,h:0,r:R,t:m})
    eq('mixed decomposition',P,L*u*u+E*lin*lin)

def perturb(slope=-1):
    m=c**2/D**2
    N=c*a/(s*D)
    r0=1/D
    d=(a*m-c*lam,b*(m-lam),m-lam)
    W=flows('G',N*b/D,N/D,r0+slope*e/(b*D**2),0,d)
    # Restriction to u=y=0 contains the kernel, for the full output update.
    K=raw(0,(1-e)*z+e*u,W,m*(1-e/10)).subs({u:0,y:0})
    derivative=sp.diff(K,e).subs(e,0)
    eq('kernel below cutoff',derivative.subs(v,-b*c*x/D),m*x*x*(2/D-sp.Rational(1,10)))
    z0=c*w*x+b*v
    target=2*((z0-w*v)**2+(w/b-w**2)*v*v)-m*x*x/10
    eq('kernel at cutoff',sp.expand((derivative-target).subs(b,ROOT)))
    B=sp.hessian(target.subs(b,ROOT),(x,v))/2
    eq('terminal pivot',sp.expand(B[1,1]),3*ROOT-2)  # 2*(1+w/b-w^2)
    eq('terminal Schur complement',sp.simplify(B.det()/B[1,1]),m.subs(b,ROOT)*(2*(5-3*ROOT)/7-sp.Rational(1,10)))
    require(sign(2*(5-3*ROOT)/7-sp.Rational(1,10))>0,'terminal strict margin')
    eq('mix geometry',(1-e)*z+e*u,e*c/a*x+e/a*(x-a*g)+(1-e)*z)

def leading(fault=None):
    """Read polynomial coefficients from the ORIGINAL perturbed residual.

    Coordinates ordered as u-y, y, transverse displacement, x. Divide
    the last kernel rows by e. Their constant terms come from the derivative.
    Leading coefficients are determinants of constant principal blocks.
    """
    m=c*c/D**2
    N=c*a/(s*D)
    L=T*T*(m-1/T**2)/s**2
    d=(a*m-c*lam,b*(m-lam),m-lam)
    W=flows('G',N*b/D,N/D,1/D-e/(b*D**2),0,d)
    rate=m*(1-e/10)
    for active in (False,True):
        from certificate import mixed as make
        tr,wr=make('G',a,b,e,active)
        sub=(a*m-N)/c if active else 0
        eq('perturbed rate',tr,rate)
        require(W.keys()==wr.keys(),'perturbed edges')
        for edge,weight in W.items():
            eq('perturbed flow',wr[edge],sp.sympify(weight).subs(lam,sub))
    form=raw(0,(1-e)*z+e*u,W,rate)
    if fault=='kernel':
        form+=x*x
    if fault=='leading':
        form-=e*m*x*x
    # Map from the displayed coordinates to (x,u,v,y).
    change=sp.Matrix([[0,0,0,1],[1,1,0,0],
                      [a*b/D,1+b*c/D,1,-b*c/D],[0,1,0,0]])
    eq('invertible change',change.det()**2,1)
    mat=sp.hessian(form,(x,u,v,y))/2
    require(mat==mat.T,'symmetry')
    col=sp.Matrix([x,u,v,y])
    eq('entire homogeneous residual',sp.expand(form-(col.T*mat*col)[0]))
    # Polynomial over the rational-function field, no inverse powers of e.
    require(all(item.is_polynomial(e) for item in mat),'polynomial perturbation')
    base=change.T*mat.subs(e,0)*change
    deriv=change.T*mat.diff(e).subs(e,0)*change
    expected=sp.diag(sp.Matrix([[L,lam],[lam,m]]),2-b*b,0)
    for i in range(4):
        for j0 in range(i+1):
            eq('kernel base',base[i,j0],expected[i,j0])
    small=m*(2/D-sp.Rational(1,10))
    eq('kernel linear',deriv[3,3],small)
    def at(val):
        num,den=sp.fraction(sp.cancel(sp.together(val)))
        return sp.expand(num.subs(b,ROOT))*sp.radsimp(1/den.subs(b,ROOT))
    corner=deriv[2:,2:].applyfunc(at)
    pivot=3*ROOT-2
    schur=at(m)*(2*(5-3*ROOT)/7-sp.Rational(1,10))
    eq('kernel second pivot',corner[0,0],pivot)
    eq('kernel full determinant',sp.expand(corner.det()-pivot*schur))
    # After the entry identifications above, work with indeterminates for
    # the two positive block entries. No assumption on the off-block slopes.
    ll,mm,dd,ss=sp.symbols('ll mm dd ss')
    det=ll*mm-lam**2
    core=sp.Matrix([[ll,lam],[lam,mm]])
    for rank in (3,2):
        # Verify the exact factor e^orders in the leading minors by dividing
        # kernel rows. The constant matrix after division is block triangular.
        orders=[0,0,0,1] if rank==3 else [0,0,1,2]
        if rank==2 and fault=='rank':
            orders[3]=1
        for row in range(rank,4):
            for k0 in range(4):
                eq('row divisible',expected[row,k0] if rank==3 else expected[row,k0].subs(b,ROOT))
        top=sp.diag(core,dd) if rank==3 else core
        low=sp.Matrix([[ss]]) if rank==3 else corner
        free=sp.Matrix(4-rank,rank,lambda i,j:sp.Symbol('f%d%d'%(i,j)))
        scaled=top.row_join(sp.zeros(rank,4-rank)).col_join(free.row_join(low))
        goals=([ll,det,det*dd,det*dd*ss] if rank==3 else
               [ll,det,det*pivot,det*pivot*schur])
        for size in range(1,5):
            require(orders[size-1]==max(0,size-rank),'row order')
            coeff=scaled[:size,:size].det(method='berkowitz')
            eq('leading minor',sp.expand(coeff-goals[size-1]))

def exact_examples(fault=None):
    for metric,bb,den,num,last,upper in [
          ('A','6/5',156,147,'16/85','196/1105'),
          ('G','6/5',36,27,'16/121','78/605'),
          ('A','3/2',249,240,'4/25','64/415'),
          ('G','sqrt2',72,63,None,None)]:
        aa=parse('9/5')
        ans=witness(metric,aa,parse(bb))
        L=parse(last) if last else (aa-1)**2*benchmark(metric,ROOT)
        U=parse(upper) if upper else L*sp.Rational(79,80)
        eq('example lower',L,ans['lower'])
        eq('example bound',U,ans['upper'])
        require(sign(L-U)>0,'strict example')
        for val,part in zip(ans['weights'],(4,5,num)):
            eq('example weight',val,sp.Rational(part,den+int(fault=='example')))

def scalar_checks():
    eq('M landing',1-a/C,1/C)
    eq('M endpoint',1-(a+b)/C,-w/C)
    tau=c/(1+2*b)
    eq('m gap',2*tau*(c-b*tau)-tau**2,c*c/(1+2*b))
    eq('m norm',c-b*c/D,c/D)
    eq('H gap',2/(1+2*s)*(1-s/(1+2*s))-1/(1+2*s)**2,1/(1+2*s))
    eq('H norm',1-s/T,1/T)
    eq('shrink second',(1-q/b)*(x-a*g)+q/b*z,x-a*g-q*j)
    eq('one step output',(1-q/a)*x+q/a*(x-a*g),x-q*g)
    eq('large a',c*c-1,a*(a-2))

def finite():
    cases=[('1','1'),('3/2','3/2'),('9/5','6/5'),('9/5','3/2'),
           ('9/5','sqrt2'),('6/5','9/5'),('2','1'),('12/5','2/5'),
           ('3/5','14/5'),('12/5','3'),('1','9/5'),('3/2','151/100'),
           ('7/5','8/5'),('8/5','8/5'),('2','sqrt2'),('17/10','1/10')]
    for A in [True,False]:
        for i,p in cases:
            aa,bb=parse(i),parse(p)
            ans=witness('A' if A else 'G',aa,bb)
            L=ans['lower']
            eps=ans['weights'][1]*aa
            if 'convexity' in ans['case']:
                slack=aa*(2*aa*aa+2*aa*bb-3*aa-4*bb)/(aa+2*bb)**2
                eq('convexity budget',eps,(1-eps)*slack)
                eq('convexity rate',ans['upper'],(1-eps)*L)
            if 'one step'==ans['case']:
                eq('one step reduction',ans['weights'][1]*aa,cutoff('A' if A else 'G'))
            if (i,p)==('9/5','6/5'):
                eq('test lower',L,sp.Rational(16,85) if A else sp.Rational(16,121))
                require(sign(L-ans['upper'])>0,'requested example')
    print('direct checks:',2*len(cases),'schedules/metrics')

def fault(mode):
    if mode in ('kernel','rank','leading'):
        leading(mode)
    elif mode=='example':
        exact_examples(mode)
    elif mode=='slope':
        perturb(+1)
    elif mode=='identity':
        eq('false objective normalization',2/(1+2*s),1/(1+2*s))
    elif mode=='step':
        witness('G',sp.S.One,sp.S.Zero)
    elif mode=='field':
        sign(sp.sqrt(3))
    else:
        aa,bb=sp.Rational(9,5),sp.Rational(6,5)
        ans=witness('G',aa,bb)
        W=ans['dual'].copy()
        rate=ans['upper']
        weights=ans['weights']
        if mode=='balance':
            W[0,1]+=sp.Rational(1,100)
        elif mode=='negative':
            W[1,0]=-1-sp.S.One
        elif mode=='rate':
            rate/=2
        elif mode=='output':
            weights=(0,0,1)
        else:
            raise ValueError('unknown fault')
        require(positive(gram_residual('G',aa,bb,weights,rate,W)),'matrix failed')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--fault')
    args=parser.parse_args()
    if args.fault:
        fault(args.fault)
        print('control accepted')
    else:
        scalar_checks()
        for metric in (1,0):
            interpolation(metric)
            slow(metric)
            mixed(metric)
        perturb()
        leading()
        exact_examples()
        print('symbolic identities:',count)
        finite()
        print('PASS algebra and direct cases. Run regions.py for sign and coverage checks.')
