import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
def fit2(term, ns, c0, v, gs=range(0,4), al=range(-5,4), be=(-1,1,3)):
    data={n:S(n,term) for n in ns}
    res=[]
    for g in gs:
      for g2 in range(0,3):
       for a in al:
        for b in be:
          if (a+b)%2: continue
          ords=[]
          for n in ns:
              f=Z.cyclotomic(n); e=(a*n+b)//2
              num=Z([c0.p])*(1-q**n)**v; den=Z([c0.q])*(1+q**n)**g*(1+q**(2*n))**g2
              if e>=0: num*=q**e
              else: den*=q**(-e)
              ords.append(phiadic(data[n]-Fr(num,den),f)[0])
          res.append((min(ords),ords,f'q^(({a}n+{b})/2)(1-q^n)^{v} * {c0} /((1+q^n)^{g}(1+q^2n)^{g2})'))
    res.sort(key=lambda x:-x[0]); return res[:5]
from fractions import Fraction
from flint import fmpq
for name,term,c in [('VII',term7,fmpq(1,2)),('IX',term9,fmpq(3,8))]:
    print(name)
    for r in fit2(term,[5,7,11,13],c,2): print('  ',r)
    sys.stdout.flush()
