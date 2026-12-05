import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from xvii_trunc import *
for n in [3,9,15,17,19,21,23,25,27]:
    eps=(-1)**((n-1)//2)
    D=S(n,term17)-Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    out=[]
    for d in [dd for dd in range(2,n+1) if n%dd==0]:
        v,_=phiadic(D,Z.cyclotomic(d)); out.append(f'Phi_{d}^{v}')
    print('n=',n,':',', '.join(out)); sys.stdout.flush()
