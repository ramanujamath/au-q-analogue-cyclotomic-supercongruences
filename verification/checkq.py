from mpmath import mp, mpf, qp
mp.dps=40
def P(a,q,n): return qp(a,q,n)
def Pinf(a,q): return qp(a,q)
def xvii(q,N=60):
    s=0
    for n in range(N):
        num=q**(2*n*n)*(1-q**(6*n+1))*(1+q**(4*n)+q**(2*n+1)-6*q**(6*n+1)+q**(8*n+2)+q**(10*n+1)+q**(12*n+2))*P(q**4,q**4,2*n)*P(q,q**2,n)**8
        den=(q**(4*n)+1)*(q**(2*n+1)+1)*P(q**2,q**2,2*n)**2*P(q**4,q**4,n)**6
        s+=num/den
    return s
def rhs17(q): return Pinf(q,q**2)**4/(Pinf(q**2,q**4)**2*Pinf(q**4,q**4)**6)
def vii(q,N=80):
    s=0
    for n in range(N):
        s+=(-1)**n*q**(n*n)*(q**(2*n+1)-4*q**(4*n+1)+q**(6*n+1)+q**(8*n+2)+1)*P(q,q**2,n)**6/((q**(2*n+1)+1)*P(q**2,q**2,2*n)*P(q**2,q**2,n)**4)
    return s
def rhs4(q): return Pinf(q,q**2)**4/Pinf(q**2,q**2)**4
for qq in [mpf('0.3'),mpf('0.7')]:
    print(qq,'XVII:',mp.nstr(xvii(qq)-rhs17(qq),5),'  VII:',mp.nstr(vii(qq)-rhs4(qq),5))
