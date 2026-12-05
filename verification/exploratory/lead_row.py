import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
from flint import fmpq
for n in [13,17]:
    f=Z.cyclotomic(n); Qf=Q(f); m=(n-1)//2
    print('n=',n)
    for k in range(n):
        v,u=phiadic(Fhat2(n,k),f)
        if v!=5: print('  k=',k,'ord',v); continue
        r=modf(u,f,1)
        cand=Fr(ONE-q**(8*k+4))*inv(om(2*n-4*k-3)*om(2*n-4*k-3)*om(2*n-4*k-1)*om(2*n-4*k-1))*Fr((ONE-q)**5)
        cv,cu=phiadic(cand,f); assert cv==0
        cr=modf(cu,f,1)
        g,s,t=cr.xgcd(Qf); ratio=(r*s/g[0])%Qf
        hit=None
        for j in range(n):
            tt=(ratio*Q(q**((n-j)%n)))%Qf
            if tt.degree()<=0: hit=(j,tt[0] if tt.degree()==0 else 0); break
        print('  k=',k,' ratio = c*q^j :',hit)
    sys.stdout.flush()
