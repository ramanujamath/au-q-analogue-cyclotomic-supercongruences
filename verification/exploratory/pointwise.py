from mpmath import mp, mpc, mpf, exp, pi, binomial
from collections import defaultdict
from blocks import blocks_Fhat, blocks_R, special_ks
from local import term_series
mp.dps=40
def decomp(num,den,mono,sign,n,z):
    """per-residue second-order log coefficient L2_r, plus constant part; also L1 total"""
    L1=defaultdict(lambda: mpc(0)); L2=defaultdict(lambda: mpc(0))
    def add(e,mult):
        if e%n==0:
            s=e//n
            # log((1-(1+x)^s)/(-s x)) = log(1 + (s-1)/2 x + (s-1)(s-2)/6 x^2 ...)
            a1=mpf(s-1)/2; a2=mpf((s-1)*(s-2))/6
            L1[0]+=mult*a1; L2[0]+=mult*(a2-a1*a1/2)
        else:
            lam=mpf(e)/n; r=e%n; h=z**r/(1-z**r)
            L1[r]+=mult*(-h*lam)
            L2[r]+=mult*(-h*lam*(lam-1)/2 - h*h*lam*lam/2)
    m=mono
    for e in num:
        if e<0: m+=e; add(-e,1)
        else: add(e,1)
    for e in den:
        if e<0: m-=e; add(-e,-1)
        else: add(e,-1)
    lam=mpf(m)/n
    L1[0]+=lam; L2[0]+=-lam/2
    return L1,L2
for n in [11,13,17]:
    z=exp(2j*pi/n); m=(n-1)//2; k1,k2=special_ks(n)
    VR,serR=term_series(*blocks_R(n),n,z)
    KR=serR[0]
    T=defaultdict(lambda: mpc(0))
    # R x^5 coefficient relative (x^3 based): serR[2]
    T[0]-=serR[2]/KR
    L1R,L2R=decomp(*blocks_R(n),n,z); l1R=sum(L1R.values())
    for k,c in [(k1,mpf(-1)/8),(k2,mpf(9)/8)]:
        L1,L2=decomp(*blocks_Fhat(n,k),n,z)
        l1=sum(L1.values())
        # t = c*KR*exp(L): x^2 coeff relative = L2 + l1^2/2, with l1 == l1R numerically
        for r,v in L2.items(): T[r]+=c*v
        T[0]+=c*l1*l1/2
    for k in range(n):
        if k in (k1,k2,m): continue
        V,ser=term_series(*blocks_Fhat(n,k),n,z)
        assert V==5
        T[(-4*k-2)%n]+=ser[0]/KR
    tot=sum(T.values())
    pair=[T[r]+T[n-r] for r in range(1,(n+1)//2)]
    print('n=',n,' total=',mp.nstr(abs(tot),3),' |T_r+T_{n-r}|:',[mp.nstr(abs(p),3) for p in pair],' T0=',mp.nstr(T[0],5))
