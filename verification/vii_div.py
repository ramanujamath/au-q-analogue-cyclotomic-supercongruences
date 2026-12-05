import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from vii_row import *
for n in [9,15,21,25]:
    out={}
    for d in range(3,n):
        if n%d: continue
        f=Z.cyclotomic(d)
        out[d]=min(phiadic(Fr(Z([-1]))*Rvii(n,k)*Fvii(n,k),f)[0] for k in range(n))
    print(n,out); sys.stdout.flush()
