import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from xvii_trunc import *
cache={}
def Sn(n):
    if n not in cache: cache[n]=S(n,term17)
    return cache[n]
cands={
 'q^{1-n}(1-q^n)^3/(1+q^n)': lambda n:(q*(1-q**n)**3, q**n*(1+q**n)),
 'q(1-q^n)^3/(1+q^{3n})': lambda n:(q*(1-q**n)**3, 1+q**(3*n)),
 'q(1-q^n)^3/(q^{2n}+q^{n})...same as first': lambda n:(q*(1-q**n)**3, q**n+q**(2*n)),
 'q(1-q^n)^3 /(2 q^{3n/2})~ q^{1-3n}... (2q^{3n})^-1*..': lambda n:(q*(1-q**n)**3, Z([2])*q**(3*n)) ,
 'q(1-q^n)^3 (1+q^{2n})/(2q^{2n}(1+q^n))?': lambda n:(q*(1-q**n)**3*(1+q**(2*n)), Z([2])*q**(2*n)*(1+q**n)),
}
for name,fn in cands.items():
    res=[]
    for n in [5,7,11,13]:
        eps=(-1)**((n-1)//2); a,b=fn(n)
        D=Sn(n)-Fr(Z([eps])*a,b)
        v,_=phiadic(D,Z.cyclotomic(n)); res.append(v)
    print(name, res); sys.stdout.flush()
