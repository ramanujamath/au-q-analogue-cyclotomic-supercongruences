import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
from flint import fmpq
def gbin(N,K): return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
for name,term,c in [('VII',term7,fmpq(1)),('IX',term9,fmpq(3,4))]:
  for s in (1,-1):
    ords=[]
    for n in [5,7,11,13,17]:
        e=(n-1)//2; h_num=gbin(2*n,n); h_den=1+q**(n*n)
        num=Z([c.p])*(1-q**n)**2; den=Z([c.q])*q**e*(1+q**n)
        if s>0: num*=h_num; den*=h_den
        else: num*=h_den; den*=h_num
        D=S(n,term)-Fr(num,den)
        ords.append(phiadic(D,Z.cyclotomic(n))[0])
    print(name,'h^',s,ords); sys.stdout.flush()
