import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
    from unit17b import ident
for n in [13,17,19]:
    f=Z.cyclotomic(n); Qf=Q(f); m=(n-1)//2
    out=[]
    for k in range(n):
        v,u=phiadic(Fhat2(n,k),f)
        if v!=5: continue
        r=modf(u,f,1)
        cand=Fr(ONE-q**(8*k+4))*inv(om(2*n-4*k-3)*om(2*n-4*k-3)*om(2*n-4*k-1)*om(2*n-4*k-1))
        cv,cu=phiadic(cand,f); cr=modf(cu,f,1)
        g,s,t=cr.xgcd(Qf); ratio=(r*s/g[0])%Qf
        out.append((k,ident(ratio,n,f,maxb=6)))
    print('n=',n); [print('  ',o) for o in out]; sys.stdout.flush()
