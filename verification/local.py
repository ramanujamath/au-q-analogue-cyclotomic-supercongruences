from mpmath import mp, mpc, mpf, exp, pi, binomial, log
from blocks import blocks_Fhat, blocks_R, special_ks
mp.dps=50
ORD=8
def ser_log1p_shift(c):  # log of series c (c[0]!=0) -> (log c0, series of log(c/c0)) length ORD
    c0=c[0]; a=[x/c0 for x in c]
    # log(1+u), u = a-1 (a[0]=1)
    L=[mpc(0)]*ORD
    for j in range(1,ORD):
        s=a[j]*j
        for i in range(1,j): s-= i*L[i]*a[j-i]
        L[j]=s/j
    return c0,L
def term_series(num,den,mono,sign,n,z):
    V=0; logK=mpc(0); K=mpc(sign); L=[mpc(0)]*ORD
    def add(e,mult):
        nonlocal V,K,L
        if e%n==0:
            s=e//n
            c=[-binomial(s,j+1) for j in range(ORD)]   # (1-(1+x)^s)/x
            V_add=1
        else:
            lam=mpf(e)/n; ze=z**(e%n)
            c=[1-ze]+[-ze*binomial(lam,j) for j in range(1,ORD)]
            V_add=0
        c0,l=ser_log1p_shift(c)
        V+=mult*V_add; K*=c0**mult
        for j in range(ORD): L[j]+=mult*l[j]
    for e in num:
        if e<0: K*=-1; add_mono=e; add(-e,1); 
        else: add(e,1)
    for e in den:
        if e<0: K*=-1; add(-e,-1)
        else: add(e,-1)
    # monomials: q^mono and those from negative exponents
    m=mono+sum(e for e in num if e<0)-sum(e for e in den if e<0)
    K*=z**(m%n) if m>=0 else z**(-((-m)%n))
    lam=mpf(m)/n
    for j in range(1,ORD): L[j]+= ( (-1)**(j+1)*lam/j )
    # exp(L) series
    E=[mpc(0)]*ORD; E[0]=mpc(1)
    for j in range(1,ORD):
        s=mpc(0)
        for i in range(1,j+1): s+= i*L[i]*E[j-i]
        E[j]=s/j
    return V,[K*e for e in E]
def S_minus_R(n,M=None):
    z=exp(2j*pi/n); M=M or n
    tot=[mpc(0)]*12
    for k in range(M):
        V,ser=term_series(*blocks_Fhat(n,k),n,z)
        for j in range(ORD):
            if V+j<12: tot[V+j]+=ser[j]
    V,ser=term_series(*blocks_R(n),n,z)
    for j in range(ORD):
        if V+j<12: tot[V+j]-=ser[j]
    return tot
if __name__=='__main__':
    import sys
    for n in [11,13,27]:
        t=S_minus_R(n); print(n,[mp.nstr(abs(c),3) for c in t[:9]])
