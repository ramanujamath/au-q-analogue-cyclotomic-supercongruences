import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
import cmath
n=17; f=Z.cyclotomic(n); Qf=Q(f)
z=cmath.exp(2j*cmath.pi/n)
def ev(p): return sum(complex(float(p[i]))*z**i for i in range(p.degree()+1))
vals={}
for k in range(n):
    v,u=phiadic(Fhat2(n,k),f)
    if v!=5: continue
    r=modf(u,f,1)
    cand=Fr(ONE-q**(8*k+4))*inv(om(2*n-4*k-3)*om(2*n-4*k-3)*om(2*n-4*k-1)*om(2*n-4*k-1))*Fr((ONE-q)**5)
    cv,cu=phiadic(cand,f); cr=modf(cu,f,1)
    vals[k]=ev(r)/ev(cr)
for k,vv in vals.items(): print(k, round(abs(vv),6), round(cmath.phase(vv)/(2*cmath.pi/n),4))
