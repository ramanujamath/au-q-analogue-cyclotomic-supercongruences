from symbeng import *
from fractions import Fraction as Fq
def k0_blocks():
    B=[]
    B.append((0,4,1,0,1,+1))            # 1-q^4  (8k+4 at k=0)
    B.append((0,4,4,1,1,+1))            # (q^4;q^4)_{n+1}
    B.append((0,1,2,Fq(1,2),Fq(1,2),+8))# (q;q^2)_N^8
    B.append((1,-2,1,0,1,-2))           # 1-q^{n-2}  ^2 den
    B.append((1,0,1,0,1,-2))            # 1-q^{n} ^2 den
    B.append((0,2,2,1,1,-2))            # (q^2;q^2)_{n+1}^2 den
    B.append((0,4,4,Fq(1,2),Fq(1,2),-6))# (q^4;q^4)_N^6 den
    B.append((2,2,1,0,1,+4))            # (1-q^{2n+2})^4
    B.append((4,4,1,0,1,-1))            # 1-q^{4n+4}
    B.append((2,0,1,0,1,+1))            # 1-q^{2n}
    B.append((2,2,1,0,1,+2))            # (1-q^{4N-4k})^2 = (1-q^{2n+2})^2
    # R^{-1}
    B.append((1,0,1,0,1,-4)); B.append((2,0,1,0,1,+1))
    # T(z^2)^{-1} = z^{-2} (1-z^2)^4/(1-z^4)
    B.append((0,2,1,0,1,+4)); B.append((0,4,1,0,1,-1))
    return B
def kmono(c):
    n=8*t+c; N=(n+1)/2
    return 2*N*N - 4 - (1-n) - 2
# validate block list numerically against blocks.py for k=0
from blocks import blocks_Fhat, blocks_R
from collections import Counter
for n in [13,15,17]:
    N=(n+1)//2; a=blocks_Fhat(N,0); b=blocks_R(n)
    want=Counter()
    for e in a[0]: want[e]+=1
    for e in a[1]: want[e]-=1
    for e in b[0]: want[e]-=1
    for e in b[1]: want[e]+=1
    want[2]+=4; want[4]-=1
    got=Counter()
    for (al,be,st,ga,de,mu) in k0_blocks():
        L=int(ga*n+de); s0=al*n+be
        for j in range(L): got[s0+st*j]+=mu
    print(n,'k0 blocks match:',{e:v for e,v in want.items() if v}=={e:v for e,v in got.items() if v}, ' mono',a[2]-b[2]-2, kmono(n%8 if False else 0).subs(t,0) if False else '')
def value_kappa(c):
    n=8*t+c; m=4*t+sp.Rational(c-1,2)
    pieces,mults,mono,signexp=analyse(c,k0_blocks(),0)
    mono+= kmono(c); signexp+= m
    segs=segments(c,pieces)
    Ctots=set(); E=mono; sexp=signexp
    for (rho,first,last,members) in segs:
        Ctots.add(sum(p[3] for p in members))
        cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
        for p in members:
            if p[4]:
                sexp+= p[3]*cnt; E+= -p[3]*sp.summation(rr,(i_,0,cnt-1))
    if len(Ctots)!=1: return 'mult not constant %s'%Ctots
    twoC=Ctots.pop(); C=sp.Rational(twoC,2)
    val=sp.Integer(1)
    for s,mu in mults: val*=sp.Integer(-s)**mu
    E+= C*m*(m+1)/2; sexp+= C*m
    return dict(twoC=twoC, val_times_n_pow=(val, 'n^%s'%C), E_over_n=sp.factor(sp.simplify(E/n)), sign=sp.expand(sexp))
for c in [1,3,5,7]:
    print('c=',c, value_kappa(c))
