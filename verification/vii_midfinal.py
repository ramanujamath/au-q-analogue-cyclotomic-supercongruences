from vii_midcheck import *
def final(c):
    n=8*t+c; m=4*t+sp.Rational(c-1,2)
    pieces,mults,mono,signexp=analyse(c,mid_sym_blocks(),0)
    mono+= n**2+(n-1)/2
    mults=list(mults)+[(2*n,1),(n,-1)]
    segs=segments(c,pieces)
    E=mono; sexp=signexp; consts={1:sp.Integer(0),2:sp.Integer(0)}; local={1:sp.Integer(0),2:sp.Integer(0)}; locdev=0
    hh=sp.Symbol('h')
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
        uniform = (Ct==0) and all(sp.simplify(v)==0 for d,v in tot[1].items() if d>0) and all(sp.simplify(v-8)==0 for d,v in tot[2].items() if d>0) and set(d for d in tot[2] if d>0 and sp.simplify(tot[2][d])!=0)<= {1,2}
        if not uniform:
            assert first.A==0 and last.A==0 and first.B==last.B==1, ('nonuniform nonlocal',rho,first,last)
            locdev+=Ct
            for o in (1,2):
                poly=sum(sp.simplify(v.subs(r,1))*h1**d for d,v in tot[o].items())
                local[o]+= poly
        else:
            if Ct!=0: return 'Ct long nonzero'
            for o in (1,2):
                for d,v in tot[o].items():
                    v=sp.simplify(v)
                    expect = 0 if o==1 or d==0 else 8
                    if d>0 and sp.simplify(v-expect)!=0: return f'unexpected residual o={o} d={d} {v}'
                    if d==0: consts[o]+=sp.summation(v.subs(r,rr),(i_,0,cnt-1))
    val=sp.Integer(1)
    S_=sp.Symbol('S')
    for s,mu in mults:
        val*= (-s)**mu
        mc=mult_coeffs(S_)
        for o in (1,2): consts[o]+= mu*mc[o].subs(S_,s)
    for o in (1,2): consts[o]+= (mono/n)*sp.Rational((-1)**(o+1),o)
    Q0,L1,L2=Q_expansion()
    sub={t:(NN-c)/8, h1:zz/(1-zz)}
    b1=sp.simplify((consts[1]+local[1]+L1).subs(sub))
    fullsum=-(NN**2-1)/3     # sum_{r'=1}^{m} 8 h(1+h)
    b2=sp.simplify((consts[2]+local[2]-8*h1-8*h1**2+fullsum+L2).subs(sub))
    Ee=sp.expand(E.subs(t,(NN-c)/8))
    return dict(locdev=locdev, Q0=Q0, val=sp.simplify(val.subs(t,(NN-c)/8)), sign_exp=sp.expand(sexp.subs(t,(NN-c)/8)), E=Ee, b1=b1, b2=sp.factor(b2), target=sp.factor(-5*(NN**2-1)/24))
for c in [1,3,5,7]:
    print('c=',c, final(c))
