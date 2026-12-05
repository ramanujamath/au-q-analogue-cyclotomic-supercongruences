import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
from flint import fmpq
for name,term,c in [('VII',term7,fmpq(1)),('IX',term9,fmpq(3,4))]:
  for n in [3,5,7,9,11,13,15,17,19,21]:
    e=(n-1)//2
    D=S(n,term)-Fr(Z([c.p])*(1-q**n)**2, Z([c.q])*q**e*(1+q**n))
    out=[f'Phi_{d}^{phiadic(D,Z.cyclotomic(d))[0]}' for d in range(2,n+1) if n%d==0]
    print(name,n,', '.join(out)); sys.stdout.flush()
