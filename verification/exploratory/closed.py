import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
    from special import cyclo_exps
from collections import Counter
from math import gcd
import sympy as sp
def exps_of(F):
    D=max(F.n.degree(),F.d.degree())+1
    en,un=cyclo_exps(F.n,D); ed,ud=cyclo_exps(F.d,D)
    e=Counter(en); e.subtract(Counter(ed)); return {d:v for d,v in e.items() if v}, D, (un,ud)
def atom_exp(b,N,d):
    return N//(d//gcd(d,b)) if N>=0 else None
def fit(n,k,which):
    eps=(-1)**((n-1)//2)
    R=Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    t=Fhat2(n,k)*mono(-4)
    ratio=Fr(t.n*R.d,t.d*R.n)
    e,D,units=exps_of(ratio)
    # candidate atoms: (b, N) with N in a set of affine forms in n,k
    Ns=sorted(set([n,2*n,3*n,4*n,k,2*k,4*k,n-k,n+k,2*n-2*k,2*n+2*k,n-2*k,n+2*k,2*k+1,4*k+1,4*k+2,4*k+3,n-2*k-1,n-2*k-2,2*n-4*k-2,2*n-4*k-1,2*n-4*k-3,4*n-4*k,4*n+4*k,n+2*k+1, 2*k+2,(n-1)//2,(n+1)//2, n-1,2*n-1,4*k+4]))
    Ns=[N for N in Ns if N>=0]
    atoms=[(b,N) for b in (1,2,4) for N in Ns]
    ds=list(range(1,D+1))
    M=sp.Matrix([[atom_exp(b,N,d) for (b,N) in atoms] for d in ds])
    y=sp.Matrix([e.get(d,0) for d in ds])
    sol=None
    # least-norm integer: use sympy solve via gauss_jordan
    try:
        x,params=M.gauss_jordan_solve(y)
        x=x.subs({p:0 for p in params})
        sol={atoms[i]:x[i] for i in range(len(atoms)) if x[i]!=0}
    except Exception as ex:
        sol=str(ex)
    return sol,units
for n in [11,19]:
    k1=(n-3)//4
    print('n=',n,'k1=',k1, fit(n,k1,1))
