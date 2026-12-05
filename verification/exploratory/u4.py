import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from xvii_trunc import *
    from unit17b import ident
for n in [7,11,13,17,19]:
    eps=(-1)**((n-1)//2); f=Z.cyclotomic(n)
    D=S(n,term17)-Fr(Z([eps])*q*(1-q**n)**3,Z([2]))
    v,u=phiadic(D,f); r=modf(u,f,1)
    print(n,v,ident(r,n,f,maxb=6)); sys.stdout.flush()
