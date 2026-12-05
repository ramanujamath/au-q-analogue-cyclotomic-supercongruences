import cmath
from vii_midcheck import *
import vii_midfinal as VF
n=21; c=5; tv=2; z=cmath.exp(2j*cmath.pi/n)
# replicate final() but keep pieces
nS=8*t+c
pieces,mults,mono,signexp=analyse(c,mid_sym_blocks(),0)
mono+= nS**2+(nS-1)/2
mults=list(mults)+[(2*nS,1),(nS,-1)]
segs=segments(c,pieces)
consts1=0; local1=0
for (rho,first,last,members) in segs:
    cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
    tot={}
    for p in members:
        pe=poly_of_element(p,nS)
        for d,v in pe[1].items(): tot[d]=tot.get(d,0)+v
    if first.A==0 and last.A==0:
        local1+=sum(sp.simplify(v.subs(r,1))*h1**d for d,v in tot.items())
    else:
        for d,v in tot.items():
            if d==0: consts1+=sp.summation(sp.simplify(v).subs(r,rr),(i_,0,cnt-1))
S_=sp.Symbol('S'); mc=mult_coeffs(S_)
mcon=sum(mu*mc[1].subs(S_,s) for s,mu in mults)
monoc=mono/nS
Q0,L1,L2=Q_expansion()
vals=dict(consts=complex(consts1.subs(t,tv)), local=complex(local1.subs({t:tv,h1:z/(1-z)})), mults=complex(mcon.subs(t,tv)), mono=complex(monoc.subs(t,tv)), Q=complex(L1.subs({zz:z,NN:n})))
print(vals, 'sum', sum(vals.values()))
# also long-segment nonconstant terms at order 1 should vanish -> check by direct numeric
