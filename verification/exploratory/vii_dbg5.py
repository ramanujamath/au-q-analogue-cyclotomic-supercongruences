from vii_midcheck import *
n=21; c=5; tv=2
nS=8*t+c
pieces,mults,mono,signexp=analyse(c,mid_sym_blocks(),0)
segs=segments(c,pieces)
for (rho,first,last,members) in segs:
    if first.A==0 and last.A==0: continue
    cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
    v0=0
    for p in members:
        pe=poly_of_element(p,nS); v0+=pe[1].get(0,0)
    v0=sp.simplify(v0)
    sym=sp.summation(v0.subs(r,rr),(i_,0,cnt-1)).subs(t,tv)
    L=int(first.expr().subs(t,tv)); H=int(last.expr().subs(t,tv))
    direct=sum(v0.subs({t:tv,r:x_}) for x_ in range(L,H+1,4))
    print(rho,first,last,'v0=',v0,' sym=',sp.nsimplify(sym),' direct=',sp.nsimplify(direct))
