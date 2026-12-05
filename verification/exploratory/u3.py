import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
    from unit17b import ident
from flint import fmpq
for name,term,c in [('VII',term7,fmpq(1,2)),('IX',term9,fmpq(3,8))]:
  for n in [7,11,13,17,19]:
    f=Z.cyclotomic(n); e=(n+1)//2
    D=S(n,term)-Fr(Z([c.p])*q**e*(1-q**n)**2,Z([c.q]))
    v,u=phiadic(D,f); r=modf(u,f,1)
    print(name,n,v,ident(r,n,f,maxb=5)); sys.stdout.flush()
