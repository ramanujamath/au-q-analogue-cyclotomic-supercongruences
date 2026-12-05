import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from micro import Sa, ONE
from qtools import *
for n in [5,7,11]:
    f=Z.cyclotomic(n)
    for aval in [2,3]:
        s=Sa(n,Fr(Z([aval])))
        print('n=',n,'a=',aval,' ord_Phi_n S_n(a) =',phiadic(s,f)[0])
    sys.stdout.flush()
