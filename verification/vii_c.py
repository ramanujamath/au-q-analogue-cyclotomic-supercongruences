import io,contextlib,sys,cmath
with contextlib.redirect_stdout(io.StringIO()):
    from vii_row import *
def gbin(N,K): return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
def ev(p,z): return sum(complex(float(p[i]))*z**i for i in range(p.degree()+1)) if p.degree()>=0 else 0
for n in [7,11,13]:
    f=Z.cyclotomic(n); m=(n-1)//2; z=cmath.exp(2j*cmath.pi/n)
    RB=Fr((1-q**n)**2*gbin(2*n-1,n-1), q**((n-1)//2)*(1+q**(n*n)))
    vR,uR=phiadic(RB,f); KR=ev(modf(uR,f,1),z)/(z-1)**2
    cs=[]
    for k in range(n):
        if k==m: continue
        t_=Fr(Z([-1]))*Rvii(n,k)*Fvii(n,k)
        v,u=phiadic(t_,f); K=ev(modf(u,f,1),z)/(z-1)**4
        y=z**(2*k+1); s=z**(((2*k+1)*(n+1)//2)%n)
        g=s*(1+y)/(1-y)**2
        cs.append((k,round((K/KR/g).real,8),round((K/KR/g).imag,8)))
    print('n=',n,cs); sys.stdout.flush()
