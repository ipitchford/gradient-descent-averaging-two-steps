"""Exact polynomial obligations. Every theorem is the absence of a real counterexample.

All base-domain predicates are polynomial. For every other rational predicate we
also exclude undefined expressions on that base domain, BEFORE using hypotheses.
The solver gets only integers, variables, +, *, order, equality and Boolean logic.
"""
import argparse
from functools import lru_cache
import subprocess
import os
import sympy as S
from certificate import flows, slow, mixed, benchmark as H, require

Z3=os.environ.get("Z3","z3")
a,b,B,p,q,P,J,K,t,v,d,r,z,y,L,m,lam,e,delta,f,o,h,x,n,l,R,u,S0,S1=S.symbols(
    'a b B p q P J K t v d r z y L m lam e delta f o h x n l R u S0 S1')
s=a+b
c=a-1
w=b-1
C=1+a
D=1+b
T=1+s
Q=c*c*w*w
M=w*w/C**2
E=S.Eq
And,Or=S.And,S.Or
cases={}
def add(name,base,hyp,goal,mutant):
    """mutant is a deliberately false alternative conclusion on the same domain."""
    require(name not in cases,name)
    cases[name]=(And(*base),And(*hyp),And(*goal),S.sympify(mutant))

@lru_cache(None)
def poly(expr):
    if expr.is_Symbol:
        return str(expr)
    if expr.is_Integer:
        return str(expr) if expr>=0 else '(- %s)'%(-expr)
    if expr.is_Add or expr.is_Mul:
        return '('+('+' if expr.is_Add else '*')+' '+' '.join(map(poly,expr.args))+')'
    if expr.is_Pow and expr.exp.is_Integer and expr.exp>0:
        return '(* '+' '.join([poly(expr.base)]*int(expr.exp))+')'
    raise TypeError(('non-polynomial',expr))

def emit(expr,guards=None):
    if expr is S.true or expr is S.false:
        return str(expr).lower()
    if expr.func in (Or,And):
        return ('(or ' if expr.func==Or else '(and ')+' '.join(emit(x,guards) for x in expr.args)+')'
    op={'==':'=','>':'>','>=':'>=','<':'<','<=':'<='}[expr.rel_op]
    for base in expr.atoms(S.Pow):
        if base.exp<0:
            num,den=S.fraction(S.together(base.base))
            if guards is None:
                require(num.is_number and num!=0,'rational base domain')
            else:
                guards.add('(not (= '+poly(num)+' 0))')
    num,den=S.fraction(S.together(expr.lhs-expr.rhs))
    if den!=1:
        if guards is None:
            require(den.is_Integer and den>0,'base denominator')
        else:
            guards.add('(> '+poly(den)+' 0)')
    return '('+op+' '+poly(num)+' 0)'

def query(name,bad=False):
    base,hyp,goal,mutant=cases[name]
    if bad:
        goal=mutant
    decls=sorted(base.free_symbols|hyp.free_symbols|goal.free_symbols,key=str)
    guards=set()
    bh=emit(hyp,guards)
    aim=emit(goal,guards)
    valid='(and true '+' '.join(sorted(guards))+')'
    formula=f'(and {emit(base)} (or (not {valid}) (and {bh} (not {aim}))))'
    if bad:
        # Require an actual witness on the valid domain for each mutation.
        formula=f'(and {emit(base)} {valid} {bh} (not {aim}))'
    return ('(set-logic QF_NRA)\n'+''.join(f'(declare-const {i} Real)\n' for i in decls)
            +f'(assert {formula})\n(check-sat-using qfnra-nlsat)\n')

class Refutation(ArithmeticError):
    pass

def check(name,bad=False):
    script=query(name,bad)
    proc=subprocess.run([Z3,'-in','-memory:1024'],input=script,text=True,
                        capture_output=True,timeout=45)
    out=proc.stdout.strip()
    if proc.returncode or proc.stderr or out not in ('sat','unsat'):
        raise RuntimeError((name,proc.returncode,out,proc.stderr))
    if out=='sat':
        raise Refutation(name+' counterexample')

def common():
    add('clip.gap',[S0>0,S1>=0,S1<S0],[],
        [1-S0/(1+2*S0)>1/(1+2*S0),
         2/(1+2*S0)*(1-S1/(1+2*S0))-1/(1+2*S0)**2>1/(1+2*S0)],
        1-S1/(1+2*S0)<1/(1+2*S0))
    add('clip.norm',[S0>0,S1>=0,S1<S0],[],
        [1/(1+S0)<1/(1+S1)],1/(1+S0)>1/(1+S1))
    add('clip.output',[S0>0,S1>=0,S1<S0,t>0],[1/(1+S0)<t,t<1/(1+S1)],
        [1-S1*t>t,t*t>1/(1+S0)**2],1-S1*t<=t)
    add('matrix.Z',[delta>=0,z>=0,E(o,-delta),E(f,delta+z)],[],
        [f>=0,delta*f>=o*o,Or(delta>0,E(o,0))],delta*f>o*o)
    add('matrix.zero',[E(delta,0),delta*f-o*o>=0],[],[E(o,0)],f>=0)
    add('matrix.positive',[delta>0,delta*f-o*o>=0],[],[f>=0],f>0)
    add('mix.simplex',[a>1,e>0,e<1],[],
        [e*c/a>0,e/a>0,1-e>0,E(e*c/a+e/a+1-e,1)],E(e*c/a+e+1-e,1))
    add('root.P',[a>0],[Or(E(K,c),E(K,1/C)),K>=c,K>=1/C],
        [K>0, K*K>=c*c,K*K>=1/C**2,Or(E(K*K,c*c),E(K*K,1/C**2))],K*K>c*c)
    add('root.strict',[a*a>2,a>0],[],[c>0],c>1)
    add('PD.pivot',[L>0,m>0,L*m>lam**2],[],
        [L*m-lam**2>0,L*(L*m-lam**2)>0],L*m>2*lam**2)
    add('PD.below',[a>1,b>0,b*b<2],[],
        [2-b*b>0,c*c/D**2*(2/D-S.Rational(1,10))>0],2/D-1>0)
    add('PD.cutoff',[a>1,b>0,E(b*b,2)],[],
        [3*b-2>0,c*c/D**2*(2*(5-3*b)/7-S.Rational(1,10))>0],
        2*(5-3*b)/7-S.Rational(1,4)>0)
    add('PD.leading',[L>0,L*m>lam**2,d>0,t>0],[],
        [L>0,L*m-lam**2>0,(L*m-lam**2)*d>0,(L*m-lam**2)*d*t>0],
        (L*m-lam**2)*d*t<0)
    add('PD.tail',[p>0,q>=0,e>0,e<=1],[e<=p/(2*(p+q))],
        [p-e*q>0,p-e*q>=p/2],p-e*q>=p)
    add('PD.weights',[b>0,e>0,e<1,e<b,t>=0],[t>=1/D**2],
        [1/D-e/(b*D**2)>0,t-e/(b*D**2)>0],t-e/(b*D**2)>=1/D**2)
    add('PD.rate',[e>0,e<1,m>0],[],[m*(1-e/10)>0,m*(1-e/10)<m],m*(1+e/10)<m)

def for_metric(metric):
    A=metric=='A'
    base=[a>0,b>0,B>1,E(2*B,3) if A else E(B*B,2)]
    def test(name,hyp,goal,bad,extra=()):
        add(metric+'.'+name,[*base,*extra],hyp,goal,bad)
    Hf=lambda t:H(metric,t)
    hb=Hf(B)
    hh=Hf(s)
    mm=c*c*Hf(b)
    W=flows(metric,0,S.Rational(1,2) if A else 1/C,0,0,(a*Hf(a),0,Hf(a)))
    add(metric+'.one',[*base[2:],a>=0,a<=B],[],
        [*(val>=0 for val in W.values()),(3-2*a if A else 2-a*a)>=0,
         Hf(a)>=c*c,E(hb,(B-1)**2)],Hf(a)>c*c)
    test('one.output',[h>0,e>=0,e<=1],
         [h*e>=0,h*e<=h,Or(And(h<=B,h*e<=h),And(h>B,B/h<1,B/h>0))],
         h*e<h,[h>0])
    test('one.long',[a>B],[c*c>Hf(a),c*c>hb],c*c<hb)
    test('one.monotone',[b>a],[Hf(a)>Hf(b)],Hf(a)<Hf(b))
    test('lower.M',[b>1],[1/C>0,1/C<1,-w/C<0],-w/C>0)
    tau=c/(1+2*b) if A else c/D
    test('lower.m',[a>1],[tau>0,c>=tau,c-b*tau>=tau],c-b*tau<tau)
    test('lower.smallB',[b<=B],[M<=hh,Q<=mm],M>hh)
    test('lower.largeB',[b>=B],[mm<=Q],mm<Q)
    test('lower.smallA',[a<=1],[mm<=hh],mm>hh)
    test('large.first',[a>2],[B/a>0,B/a<1,hb>hh,
          Or(And(b<=B,mm>hb),And(b>B,Q>hb))],hb<=hh)
    # Exhaustive decision tree. Both choices of the maximum are admissible at a tie.
    slowcell=And(hh>=Q,hh>=M,hh>=mm)
    mixcell=And(a>1,a<=2,b<=B,mm>hh)
    second=And(a<=2,b>B,Or(Q>hh,M>hh))
    test('cover',[],[Or(a>2,slowcell,mixcell,second)],Or(a>2,slowcell,second))
    test('threshold',[Or(Q>hh,M>hh,mm>hh)],
         [Or(Q>hh,And(b>1,M>hh),And(a>1,mm>hh))],Or(Q>hh,M>hh))
    test('second.max',[Or(E(P,c*c),E(P,1/C**2)),P>=c*c,P>=1/C**2,b>B],
         [P>0,P*w*w>=Q,P*w*w>=M,P*w*w>=mm,Or(E(P*w*w,Q),E(P*w*w,M))],P*w*w>Q)
    # Here x,y,t,v represent Q,M,H(a+b),H(a+B). The real-order step
    # is uniform in all four inputs and needs no elimination of step sizes.
    test('second.split',[Or(x>t,y>t),Or(E(J,x),E(J,y)),J>=x,J>=y,t<v],
         [J>t,Or(J>v,And(J<=v,J>t))],J>v)
    test('second.cut',[b>B,P>0,P>=c*c,P>=1/C**2,P*w*w>Hf(a+B)],
         [P*w*w>c*c*hb,P*w*w>Hf(a+B),(B-1)**2/C**2<=Hf(a+B),
          Or(c*c*hb<=Hf(a+B),a>1)],P*w*w<=c*c*hb)
    # Under J=K^2 w^2 the inverse of H uses only rational functions.
    inv=(1/(K*K*w*w)-1)/2-a if A else 1/(K*w)-1-a
    test('second.inverse',[Hf(s)<K*K*w*w,K*K*w*w<=Hf(a+B)],
         [inv>=B,inv<b,E(Hf(a+inv),K*K*w*w)],inv>=b,[K>0,b>B])
    test('second.margin',[b>p,p>=B,P>0],
         [P*w*w-P*(p-1)**2>0,E(P*w*w-P*(p-1)**2,P*(b-p)*(b+p-2))],P*w*w-P*(p-1)**2<=0)
    step=(P*w*w-P*(p-1)**2)/(4+4*P*w)
    test('second.min',[E(d,step)|E(d,(b-p)/2),d<=step,d<=(b-p)/2],
         [d>0,p+d<b,(2+2*P*w)*d< P*w*w-P*(p-1)**2,
          2*(2+2*P*w)*d<=P*w*w-P*(p-1)**2],p+d>=b,
         [b>p,p>=B,P>0])
    test('second.secant',[p<q,q<b,P>0],
         [Hf(a+p)>Hf(a+q),Hf(a+p)-Hf(a+q)<=2*(q-p),
          P*((q-1)**2-(p-1)**2)>0,P*((q-1)**2-(p-1)**2)<=2*P*w*(q-p)],Hf(a+p)<=Hf(a+q),[q>=B,p>=B])
    test('second.consume',[J>v,t>=0,t< J-v,y>0,z>=0,y+z<=t],
         [v+z<J-y,J-y<J],v+z>=J-y)
    test('second.apply',[P>=c*c,P>=1/C**2,P*(q-1)**2<Hf(a+q)],
         [c*c*(q-1)**2<Hf(a+q),(q-1)**2/C**2<Hf(a+q),c*c*Hf(q)<Hf(a+q),
          0<q/b,q/b<1],c*c*Hf(q)>=Hf(a+q),[q>=B,b>q])
    # t=H(a+q), y=P(q-1)^2, v=P(p-1)^2, z=2*P*w.
    test('second.monotone',[d>0,z>0,(2+z)*d<J-v,
         J>t,J-t<=2*d,y-v<=z*d],[y<t,t<J],y>=t)
    test('edges',[E(5*a,9),E(b,B)],
         [a>B,mm>hh,E(mm,Q),mm<hb,c*w>0,c*w<1],mm>=hb)
    test('edge.x0',[E(5*a,9),E(b,B),e>0,e<=1],
         [((1-e)*c*w+e)**2>mm],((1-e)*c*w+e)**2<=mm)
    test('edge.x1',[E(5*a,9),E(b,B),e>=0,e<=1],
         [c-(1-e)*b*tau>=tau,
          (2*tau*(c-(1-e)*b*tau)-tau**2 if A else tau**2)>=mm],
         c-(1-e)*b*tau<tau)
    slow_checks(metric,test,slowcell,hh,mm)
    mixed_checks(metric,test,mixcell,hh,mm)

def slow_checks(metric,test,cell,hh,mm):
    A=metric=='A'
    U,V=(2*s,a+2*b) if A else (s,b)
    beta=s/V if A else s/(b*T)
    rho=V/U
    R0=S.Rational(1,2) if A else 1/D
    L0=a/U if A else a/(s*T)
    Y=beta-w
    xi=-b*c/a
    pivot=(hh-Q)/a**2
    branches={'w':And(Y>=0,w>=R0),'R':And(Y>=0,w<R0),
              'H':And(Y<0,a*a<=2),'Z':And(Y<0,a*a>2)}
    test('slow.split',[cell],[Or(*branches.values()),rho>0,rho<1,beta>R0,
                           hh<1,pivot>=0],Or(*(cond for key,cond in branches.items() if key!='R')))
    for key,cond in branches.items():
        _,W=slow(metric,a,b,key)
        ll,nn,rr,h0=[W[k] for k in ((0,1),(0,2),(1,2),(1,0))]
        base=[cell,cond]
        test('slow.flow.'+key,base,
             [rr>=R0,rr<=beta,nn<=L0,h0<=hh,E(nn,rho*(beta-rr)),
              E(ll,L0+rho*h0-nn),*(i>=0 for i in W.values())],W[3,0]<0 if A else W[2,1]<0)
        off=xi*(rr-w)-h0
        bottom=2*D*rr-b**2-int(A)*rr**2+2*h0
        if key=='Z':
            # Reduce the two entries first. This avoids eliminating a high-degree
            # determinant with a repeated root directly in the real solver.
            surplus=(C*U/(a*V))**2*(hh-M)
            require(S.cancel(bottom-pivot-surplus)==0,'large diagonal identity')
            require(S.cancel(off+pivot)==0,'large off-diagonal identity')
            test('slow.psd.Z',base,[pivot>=0,surplus>=0],surplus<0)
            continue
        # Verify both diagonals and determinant, without assuming a positive pivot.
        test('slow.psd.'+key,base,
             [bottom>=0,pivot*bottom>=off**2,Or(pivot>0,E(off,0))],
             bottom<0)
    test('slow.largeA',[cell,branches['Z']],[c>0,xi*Y>0,xi*Y+pivot<=hh],xi*Y<0)
    # Generic zero pivot of the H branch, including a singular lower diagonal.
    test('slow.zero',[E(delta,0),delta*f-o**2>=0,E(f,z-2*o-delta),z>=0],
         [E(o,0),f>=0],f>0)

def mixed_checks(metric,test,cell,hh,mm):
    if metric=='A':
        V=a+2*b
        N=c*a/V
        slack=(1+2*b)*(1+2*s)*(mm-hh)/V**2
        _,W=mixed(metric,a,b)
        test('mix.flow',[cell],[N>0,N<=1,3-2*b>=0,slack>0,*(i>=0 for i in W.values())],N>1)
        test('mix.gain',[E(e,L/(1+L)),m>0],
             [0<e,e<1,E((1-e)*L,e),(1-e)*m<m],(1-e)*m>=m,[L>0])
        return
    N=c*a/(s*D)
    lam0=(a*mm-N)/c
    L0=T**2*(mm-hh)/s**2
    test('mix.range',[cell],[c>0,s>0,D>0],c<=0)
    test('mix.split',[cell],[a>1,mm>0,L0>0,2-b*b>=0,
                          Or(c*s>D,c*s<=D)],c*s>D)
    for active in [False,True]:
        Lm=lam0 if active else 0
        cond=[cell,c*s>D if active else c*s<=D]
        _,W=mixed(metric,a,b,active=active)
        _,W1=mixed(metric,a,b,e,active)
        test('mix.flow.'+str(int(active)),cond,
             [lam0>0 if active else lam0<=0,W[2,1]>=1/D**2,
              *(W[3,i]>0 for i in range(3)),*(i>=0 for i in W.values())],
             W[2,1]<=0,[c>0])
        test('mix.pd.'+str(int(active)),cond,
             [L0>0,mm*L0>Lm**2,mm>Lm],mm*L0<=Lm**2,[c>0])
        test('mix.vary.'+str(int(active)),cond,
             [E(W1[k],val-(e/(b*D**2) if k in ((1,2),(2,1)) else 0))
              for k,val in W.items()],E(W1[2,1],W[2,1]),[c>0,e>0])

def build():
    common()
    for label in 'AG':
        for_metric(label)

def version():
    result=subprocess.run([Z3,'--version'],capture_output=True,text=True,check=True).stdout
    require(result.split()[:3]==['Z3','version','5.1.0'],'use Z3 5.1.0')
    print(result.strip(),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--fault',help='run one false alternative, expecting a nonzero exit')
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--only',default='')
    parser.add_argument('--emit',help='print one query for inspection')
    args=parser.parse_args()
    build()
    require(len(cases)==98,'incomplete region suite')
    if args.emit:
        print(query(args.emit))
    else:
        version()
        if args.fault:
            check(args.fault,True)
            print('control accepted')
            raise SystemExit(0)
        names=[name for name in cases if args.only in name]
        require(names,'empty suite')
        for name in names:
            print('checking',name,flush=True)
            check(name)
            if args.controls:
                try:
                    check(name,True)
                except Refutation:
                    continue
                raise RuntimeError('accepted control '+name)
        trivial=[name for name in names if cases[name][2] is S.true]
        print('PASS',len(names),'region checks,',len(names) if args.controls else 0,'rejected alternatives')
        print('  of which',len(names)-len(trivial),'goals decided by Z3 and',len(trivial),
              'goals reduced to identities by SymPy before the solver:',' '.join(trivial) or 'none')
