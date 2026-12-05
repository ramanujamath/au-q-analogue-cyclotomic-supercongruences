import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
from flint import fmpq
def gbin(N,K):
    return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
results={}
for name,term,c in [('VII',term7,fmpq(1)),('IX',term9,fmpq(3,4))]:
  for s in (1,-1,2,-2):
   for shift in (0,1,-1):
    ords=[]
    for n in [5,7,11,13]:
        e=(n-1)//2; W=gbin(2*n-1,n-1); E=n*(n-1)//2 + shift*n
        num=Z([c.p])*(1-q**n)**2; den=Z([c.q])*q**e*(1+q**n)
        if s>0: num*=W**s; den*=q**(E*s)
        else: den*=W**(-s); num*=q**(E*(-s))
        D=S(n,term)-Fr(num,den)
        ords.append(phiadic(D,Z.cyclotomic(n))[0])
    print(name,'W^',s,'shift',shift,ords); sys.stdout.flush()
