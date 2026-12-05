from fractions import Fraction as F
from collections import defaultdict
from math import comb
from blocks import blocks_Fhat, blocks_R
ORD=4
def binomF(lam,j):
    r=F(1)
    for i in range(j): r*= (lam-i)
    for i in range(1,j+1): r/= i
    return r
def padd(p,q_,c=1):
    for k,v in q_.items(): p[k]=p.get(k,F(0))+c*v
def logseries_unit(c):   # c[0]==1, return log coeffs 1..ORD-1
    L=[F(0)]*ORD
    for j in range(1,ORD):
        s=c[j]*j
        for i in range(1,j): s-= i*L[i]*c[j-i]
        L[j]=s/j
    return L
def factor_log(e,n):
    """returns (is_multiple, s or r, list over x^j (j=1..ORD-1) of polynomial in h as dict deg->coef)"""
    if e%n==0:
        s=e//n
        c=[binomF(F(s),j+1)/s for j in range(ORD)]
        L=logseries_unit(c)
        return True,s,[{0:L[j]} for j in range(ORD)]
    lam=F(e,n); r=e%n
    u=[F(0)]+[binomF(lam,j) for j in range(1,ORD)]
    # log(1-h*u) = -sum_i h^i u^i / i ; compute powers of u series
    out=[dict() for _ in range(ORD)]
    upow=[F(1)]+[F(0)]*(ORD-1)
    for i in range(1,ORD):
        new=[F(0)]*ORD
        for a in range(ORD):
            for b in range(ORD-a):
                new[a+b]+=upow[a]*u[b]
        upow=new
        for j in range(ORD):
            if upow[j]!=0: out[j][i]=out[j].get(i,F(0))-upow[j]/i
    return False,r,out
def ratio_logs(numA,denA,monoA,signA,numB,denB,monoB,signB,n):
    """log(A/B) coefficients: per order j: dict r -> poly(h) ; plus constants; plus K data"""
    P=[defaultdict(dict) for _ in range(ORD)]; const=[F(0)]*ORD
    V=0; mono=monoA-monoB
    items=[(e,1) for e in numA]+[(e,-1) for e in denA]+[(e,-1) for e in numB]+[(e,1) for e in denB]
    C=defaultdict(int); rat=F(signA*signB); 
    for e,mult in items:
        if e<0:
            rat*=-1; mono+=mult*e; e=-e
        ism,x,out=factor_log(e,n)
        if ism:
            V+=mult; rat*=F(-x)**mult
            for j in range(1,ORD): const[j]+=mult*out[j][0]
        else:
            C[x]+=mult
            for j in range(1,ORD):
                padd(P[j][x],out[j],mult)
    lam=F(mono,n)
    for j in range(1,ORD): const[j]+= lam*F((-1)**(j+1),j)
    return V,rat,C,mono,P,const
def reduce_pairs(Pj,constj,n):
    """use h_{n-r} = -1-h_r; return (residual nonconstant polys for r<n/2, total constant)"""
    tot=constj; resid={}
    for r in range(1,(n+1)//2):
        p=dict(Pj.get(r,{})); q2=Pj.get(n-r,{})
        # substitute h -> -1-h into q2
        for d,c in q2.items():
            for i in range(d+1):
                coef=c*comb(d,i)*(-1)**d   # (-1-h)^d = (-1)^d (1+h)^d = (-1)^d sum C(d,i) h^i
                p[i]=p.get(i,F(0))+coef
        tot+=p.get(0,F(0))
        nz={d:c for d,c in p.items() if d>0 and c!=0}
        if nz: resid[r]=nz
    return resid,tot
def analyse_top(n):
    N=(n+1)//2; m=N-1
    A=blocks_Fhat(N,m); B=blocks_R(n)
    V,rat,C,mono,P,const=ratio_logs(*A,*B,n)
    out={'V':V}
    for j in range(1,ORD):
        resid,tot=reduce_pairs(P[j],const[j],n)
        out[j]=(len(resid),tot)
    return out
if __name__=='__main__':
    for n in [7,9,11,13,15,17,19,21,23,25,27,29,31]:
        print(n,analyse_top(n))
