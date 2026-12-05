import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
    from unit17b import ident
from flint import fmpq
for n in [11,13,17,19,23]:
    m=(n-1)//2; f=Z.cyclotomic(n)
    sp=[k for k in range(n) if (2*n-4*k-3) in (n,-n) or (2*n-4*k-1) in (n,-n)]
    eps=(-1)**m
    R=Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    out=[]
    for k,c0 in zip(sp,[fmpq(-1,8),fmpq(9,8)]):
        t=Fhat2(n,k)*mono(-4)
        ratio=Fr(t.n*R.d,t.d*R.n)
        D=ratio-Fr(Z([c0.p]),Z([c0.q]))
        v,u=phiadic(D,f); r=modf(u,f,1)
        out.append((k,'ord',v,ident(r,n,f,maxb=3)))
    print('n=',n,out); sys.stdout.flush()
