from order3 import ratio_logs
from vii_midblocks import mid_blocks
import cmath
from vii_midcheck import *
n=21; c=5; tv=2
z=cmath.exp(2j*cmath.pi/n)
num,den,mono,sign=mid_blocks(n)
V,rat,C,mono2,P,const=ratio_logs(num,den,mono,sign,[],[],0,1,n)
def evalP(Pj,cj):
    s=complex(cj)
    for r_,poly in Pj.items():
        h=z**r_/(1-z**r_)
        for d,cc in poly.items(): s+=complex(cc)*h**d
    return s
print('numeric b1 blocks:',evalP(P[1],const[1]))
# symbolic: sum segment constants + local + residual sums numerically evaluated at t=2
nS=8*t+c
pieces,mults,monoS,signexp=analyse(c,mid_sym_blocks(),0)
segs=segments(c,pieces)
tot1=0
for (rho,first,last,members) in segs:
    L=int(first.expr().subs(t,tv)); H=int(last.expr().subs(t,tv))
    for p in members:
        pe=poly_of_element(p,nS)
        for d,v in pe[1].items():
            for rr in range(L,H+1,4):
                h=z**rr/(1-z**rr)
                tot1+=complex(v.subs({t:tv,r:rr}))*h**d
monoS=monoS+nS**2+(nS-1)/2
mults=list(mults)+[(2*nS,1),(nS,-1)]
S_=sp.Symbol('S'); mc=mult_coeffs(S_)
for s,mu in mults: tot1+=complex((mu*mc[1].subs(S_,s)).subs(t,tv))
tot1+=complex((monoS/nS).subs(t,tv))
print('symbolic-structure b1 blocks evaluated:',tot1)
# per-residue compare: numeric P[1] mirrored to r'
