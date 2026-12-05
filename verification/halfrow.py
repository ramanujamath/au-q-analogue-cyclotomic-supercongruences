import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
for n in [11,13,17,19]:
    f=Z.cyclotomic(n); N=(n+1)//2
    print('n=',n,'N=',N,' ord F(N,k):',[phiadic(Fhat2(N,k),f)[0] for k in range(N)]); sys.stdout.flush()
