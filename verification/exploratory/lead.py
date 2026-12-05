import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
    from unit17b import ident
for name,term in [('VII',term7),('IX',term9)]:
    for n in [5,7,11,13,17]:
        f=Z.cyclotomic(n); s=S(n,term); v,u=phiadic(s,f); r=modf(u,f,1)
        print(name,n,v,ident(r,n,f,maxb=4)); sys.stdout.flush()
