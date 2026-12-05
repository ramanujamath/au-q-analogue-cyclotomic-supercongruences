import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from xvii_trunc import *
for n in [3,5,7,9,11,13,15,17,19,21]:
    s=S(n,term17); eps=(-1)**((n-1)//2)
    R=Fr(Z([eps])*q*(1-q**n)**3, Z([2]))
    D=s-R
    out=[]
    for d in sorted(set(dd for dd in range(2,n+1) if n%dd==0)):
        f=Z.cyclotomic(d); v,_=phiadic(D,f); out.append(f'Phi_{d}^{v}')
    # also ord of S itself at other divisors
    print('n=',n,' ord of S_n - eps*q(1-q^n)^3/2 :',', '.join(out)); sys.stdout.flush()
