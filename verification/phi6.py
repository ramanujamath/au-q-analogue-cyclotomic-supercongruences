from order3 import *
from blocks import normalize
import sys
def value_check(n,V,rat,C,mono):
    if V!=0: return 'V=%d'%V
    tot=set(C.get(r,0)+C.get(n-r,0) for r in range(1,n))
    if len(tot)!=1: return 'C asym'
    twoC=tot.pop()
    if twoC%2: return 'odd'
    Cc=twoC//2; E=mono; rat=rat*F(n)**Cc
    for r in range(1,(n+1)//2):
        rat*=(-1)**abs(Cc+C.get(n-r,0)); E+= r*Cc - r*C.get(n-r,0)
    if E%n: return 'zeta^%d'%(E%n)
    return 'ok' if rat==1 else 'value %s'%rat
bad=[]
for n in range(7,602,2):
    N=(n+1)//2; m=N-1
    V,rat,C,mono,P,const=ratio_logs(*blocks_Fhat(N,m),*blocks_R(n),n)
    vc=value_check(n,V,rat,C,mono)
    ok=vc=='ok'
    for j in (1,2):
        resid,tot=reduce_pairs(P[j],const[j],n)
        if resid or tot!=0: ok=False; vc+=' order%d fail'%j
    # valuations of generic half-row terms >= 6
    for k in range(m):
        a=normalize(*blocks_Fhat(N,k)); v=sum(vv for e,vv in a[0].items() if e%n==0)
        if v<6: ok=False; vc+=' gen k=%d v=%d'%(k,v); break
    if not ok: bad.append((n,vc))
print('Phi^6 bookkeeping failures for odd n in [7,601]:',bad[:5],len(bad))
