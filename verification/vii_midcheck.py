import sympy as sp
from symbeng import *
from vii_symb import mid_sym_blocks
zz,NN,xx,h1=sp.symbols('z n x h1')
def Q_expansion():
    y=1+xx
    qv=zz*(1+xx)**(1/NN)
    Pt=1-qv**2*y**4-y**5-qv**2*y**3-2*qv*y**4+2*qv**2*y**6+qv*y**7+qv**3*y**5+qv*y**6-qv**3*y**10
    qD=(y**5-1)*(qv**2*y**4-y)+qv*y**3*(y**2-1)**2
    Q=sp.series(Pt/qD,xx,0,3).removeO()
    Q0=sp.simplify(Q.coeff(xx,0)); Q1=sp.simplify(Q.coeff(xx,1)/Q0); Q2=sp.simplify(Q.coeff(xx,2)/Q0)
    L1=Q1; L2=sp.simplify(Q2-Q1**2/2)
    return sp.factor(Q0),sp.factor(L1),sp.factor(L2)
def run(c):
    n=8*t+c; m=4*t+sp.Rational(c-1,2)
    pieces,mults,mono,signexp=analyse(c,mid_sym_blocks(),0)
    mono+= n**2+(n-1)/2
    mults=list(mults)+[(2*n,1),(n,-1)]
    segs=segments(c,pieces)
    E=mono; sexp=signexp; consts={1:0,2:0}; local={1:{},2:{}}; locdev=0; Ct_long=set()
    for (rho,first,last,members) in segs:
        cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
        Ct=sum(p[3] for p in members)
        for p in members:
            if p[4]:
                sexp+= p[3]*cnt; E+= -p[3]*sp.summation(rr,(i_,0,cnt-1))
        tot={1:{},2:{}}
        for p in members:
            pe=poly_of_element(p,n)
            for o in (1,2):
                for d,v in pe[o].items(): tot[o][d]=tot[o].get(d,0)+v
        is_local = (first.A==0 and last.A==0)
        if is_local:
            assert first.B==last.B==1, (first,last)
            locdev+=Ct
            for o in (1,2):
                for d,v in tot[o].items():
                    local[o][d]=local[o].get(d,0)+sp.simplify(v.subs(r,1))
        else:
            Ct_long.add(Ct)
            for o in (1,2):
                for d,v in tot[o].items():
                    v=sp.simplify(v)
                    if d>0 and v!=0: return f'long segment rho={rho} [{first},{last}] order {o} h^{d}: {sp.factor(v)}'
                    if d==0: consts[o]+=sp.summation(v.subs(r,rr),(i_,0,cnt-1))
    val=sp.Integer(1)
    for s,mu in mults:
        val*= (-s)**mu
        mc=mult_coeffs(sp.Symbol('S'))
        for o in (1,2): consts[o]+= mu*mc[o].subs(sp.Symbol('S'),s)
    for o in (1,2): consts[o]+= (mono/n)*sp.Rational((-1)**(o+1),o)
    return dict(Ct_long=Ct_long, locdev=locdev, val=sp.simplify(val), sexp=sp.expand(sexp), E=sp.expand(E), consts={o:sp.factor(sp.simplify(consts[o].subs(t,(NN-c)/8))) for o in (1,2)}, local=local)
if __name__=='__main__':
    print('Q expansion:',Q_expansion())
    for c in [1,3,5,7]:
        print('c=',c, run(c))
