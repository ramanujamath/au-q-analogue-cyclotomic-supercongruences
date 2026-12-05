import io,contextlib,sys
from qtools import *
def S(N,term):
    s=Fr(Z([0]))
    for k in range(N): s=s+term(k)
    return s
def term7(k):
    num=Z([(-1)**k])*q**(k*k)*(q**(2*k+1)-4*q**(4*k+1)+q**(6*k+1)+q**(8*k+2)+1)*qpoch(1,2,k)**6
    den=(q**(2*k+1)+1)*qpoch(2,2,2*k)*qpoch(2,2,k)**4
    return Fr(num,den)
def term8(k):
    br=1+5*q**(1+2*k)+10*q**(2+4*k)+5*q**(1+6*k)*(-1+2*q**2)+5*q**(2+8*k)*(-3+q**2)+q**(10*k)*(q-24*q**3+q**5)
    num=Z([(-1)**k])*q**(5*k*k)*br*qpoch(1,2,k)**10 if False else None
    return None
def term9(k):
    br=(1+3*q**(1+2*k)+3*(q-1)*q**(1+4*k)+q**(1+6*k)*(-2-3*q+q**2)+q**(8*k)*(q-3*q**2-2*q**3)-3*(q-1)*q**(2+10*k)+3*q**(3+12*k)+q**(4+14*k))
    num=q**(2*k*k)*br*qpoch(1,2,2*k)*qpoch(1,2,k)**6
    den=(q**(2*k+1)+1)**3*qpoch(2,2,k)**2*qpoch(2,2,2*k)**3
    return Fr(num,den)
def fit(term, ns, signfn, maxv=8):
    """find RHS = sign(n)*c* q^{a+b n} (1-q^n)^v / (1+q^n)^g  maximizing Phi_n order"""
    best=None
    data={n:S(n,term) for n in ns}
    v0={n:phiadic(data[n],Z.cyclotomic(n))[0] for n in ns}
    print(' base valuations',v0)
    v=min(v0.values())
    from fractions import Fraction
    results=[]
    for g in range(0,4):
      for b in range(-3,3):
        for a in range(-3,4):
          # determine c from first n
          ords=[]
          cval=None
          ok=True
          for n in ns:
              f=Z.cyclotomic(n)
              num=Z([signfn(n)])*(1-q**n)**v; den=(1+q**n)**g
              if a+b*n>=0: num*=q**(a+b*n)
              else: den*=q**(-(a+b*n))
              R=Fr(num,den)
              # c = (S/R) mod f must be constant
              ratio=Fr(data[n].n*R.d, data[n].d*R.n)
              vv,u=phiadic(ratio,f)
              r=modf(u,f,1)
              if r.degree()>0 or vv!=0: ok=False;break
              c=r[0]
              if cval is None: cval=c
              elif c!=cval: ok=False;break
              D=data[n]-Fr(Z([c.p])*R.n, Z([c.q])*R.d)
              ords.append(phiadic(D,f)[0])
          if ok: results.append((min(ords),ords,dict(c=cval,a=a,b=b,g=g,v=v)))
    results.sort(key=lambda x:-x[0])
    return results[:4]
if __name__=='__main__':
    ns=[5,7,11,13]
    print('VII');  [print(' ',r) for r in fit(term7,ns,lambda n:1)]
    print('IX');   [print(' ',r) for r in fit(term9,ns,lambda n:1)]
