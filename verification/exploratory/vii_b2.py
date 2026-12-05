import io,contextlib,sys,cmath
with contextlib.redirect_stdout(io.StringIO()):
    from vii_row import *
def gbin(N,K): return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
def ev(p,z): return sum(complex(float(p[i]))*z**i for i in range(p.degree()+1))
for n in [7,11,13,17]:
    f=Z.cyclotomic(n); m=(n-1)//2; z=cmath.exp(2j*cmath.pi/n)
    RB=Fr((1-q**n)**2*gbin(2*n-1,n-1), q**((n-1)//2)*(1+q**(n*n)))
    mid=Fr(Z([-1]))*Rvii(n,m)*Fvii(n,m)
    U=Fr(mid.n*RB.d, mid.d*RB.n)
    D=U-Fr(Z([1]))
    v,u=phiadic(D,f)
    b2=ev(modf(u,f,1),z)/(z-1)**2
    print('n=',n,' ord(mid/RB - 1)=',v,'  b2=',complex(round(b2.real,8),round(b2.imag,8)),'  -5(n^2-1)/24=',-5*(n*n-1)/24)
