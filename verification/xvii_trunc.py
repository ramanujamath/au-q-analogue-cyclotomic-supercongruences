from qtools import *
import sys
def term17(n):
    num = q**(2*n*n)*(Z([1])-q**(6*n+1))*(1+q**(4*n)+q**(2*n+1)-6*q**(6*n+1)+q**(8*n+2)+q**(10*n+1)+q**(12*n+2))*qpoch(4,4,2*n)*qpoch(1,2,n)**8
    den = (q**(4*n)+1)*(q**(2*n+1)+1)*qpoch(2,2,2*n)**2*qpoch(4,4,n)**6
    return Fr(num,den)
def S(N, term):
    s=Fr(Z([0]))
    for k in range(N): s=s+term(k)
    return s
def analyse(n, term, trunc):
    f=Z.cyclotomic(n); s=S(trunc,term)
    v,u=phiadic(s,f)
    r=modf(u,f,1)
    # find j with r == +-q^j mod f
    hit=None
    for j in range(n):
        for sg in (1,-1):
            if (r - sg*Q(q**j)) % Q(f) == 0: hit=(sg,j)
    return v,hit
for n in [3,5,7,9,11,13]:
    v,hit=analyse(n,term17,n)
    print('n=',n,' ord_Phi_n(S_n)=',v,'  S/Phi^v mod Phi = sign,q^j:',hit); sys.stdout.flush()
