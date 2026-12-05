import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from micro import Sa, ONE
    from xvii_trunc import S as S1, term17
from qtools import *
for n in [5,7,9,11,13]:
    m=(n-1)//2; eps=(-1)**m; f=Z.cyclotomic(n)
    D=S1(m+1,term17)-Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    out=[f'Phi_{d}^{phiadic(D,Z.cyclotomic(d))[0]}' for d in range(2,n+1) if n%d==0]
    vs=[phiadic(Sa(m+1,Fr(Z([av]))),f)[0] for av in (2,3)]
    print('n=',n,' half-truncation vs RHS:',', '.join(out),'   ord S_half(a) generic a=2,3:',vs); sys.stdout.flush()
