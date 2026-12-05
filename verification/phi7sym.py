from symbeng import *
def check_phi7(c):
    n=8*t+c; m=4*t+sp.Rational(c-1,2)
    pieces,mults,mono,signexp=analyse(c,top_blocks(),0)
    N=(n+1)/2; k=N-1
    mono+= (2*N*N-4*k)+(4*k*k-4*k)-4-(1-n)
    segs=segments(c,pieces)
    kappa=-4
    plus={2%4,(2-c)%4}
    const=sp.Integer(0)
    for (rho,first,last,members) in segs:
        sigma= 1 if rho in plus else -1
        cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
        tot={}
        for p in members:
            pe=poly_of_element(p,n)
            for d,v in pe[3].items(): tot[d]=tot.get(d,0)+v
        want={1:1,2:3,3:2}
        for d in (1,2,3):
            v=sp.simplify(tot.get(d,0)+sigma*kappa*want[d])
            if v!=0: return f'segment rho={rho} [{first},{last}] h^{d}: residual {sp.factor(v)}'
        const+= sp.summation(sp.expand(tot.get(0,0)).subs(r,rr),(i_,0,cnt-1))
    for s,mu in mults: const+= mu*mult_coeffs(s)[3]
    const+= (mono/n)*sp.Rational(1,3)
    return 'constant total = %s'%sp.simplify(const)
for c in [1,3,5,7]:
    print('n=8t+%d:'%c, check_phi7(c))
