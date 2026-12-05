import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from vii_row import *
from vii_rowterm_check import direct
from vii_rowterm import row_blocks, Fq
def gbin(N,K): return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
for n in [13]:
    RB=Fr((1-q**n)**2*gbin(2*n-1,n-1), q**((n-1)//2)*(1+q**(n*n)))
    for (kA,kB) in [(0,0),(Fq(1,2),Fq(1,2)),(Fq(1,2),Fq(3,2))]:
        k=int(kA*n+kB)
        exact=Fr(Z([-1]))*Rvii(n,k)*Fvii(n,k)*Fr(RB.d,RB.n)
        num,den=direct(n,k)
        prod=Fr(ONE)
        for e in num: prod=prod*om(e)
        for e in den: prod=prod*inv(om(e))
        Bl,mono=row_blocks(kA,kB)
        mo=mono(n)
        prod=prod*mono_(int(mo)) if False else prod
        # Ptilde, D
        Bq=2*k
        D=Fr(Z([0]))
        X=2*n
        terms=[(-1,1+2*Bq+2*X),(1,2+Bq+4*X),(1,1+Bq+3*X),(-2,1+Bq+2*X),(1,1+Bq+X),(1,Bq),(-1,1+2*X)]
        for c_,e in terms: D=D+Fr(Z([c_]))*mono(e) if False else D
        from vii_row import mono as M
        D=Fr(Z([0]))
        for c_,e in terms: D=D+Fr(Z([c_]))*M(e)
        P=Pt(n,k)
        prod=prod*P*inv(D)*M(int(mo))*Fr(RB.d*0+ (1-q**(n*n)) , 1-q**(2*n*n))*Fr(1+q**(n*n)*0)
        ratio=exact*inv(prod)
        print('n=',n,'k=',k,' exact/(blocks*Ptilde/D*q^mono*(1-q^{n^2})/(1-q^{2n^2})) =',ratio.n,'/',ratio.d)
