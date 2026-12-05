from mpmath import mp, mpf, mpc
mp.dps=50
def P(a,b,n):
    r=mpf(1)
    for j in range(n): r*=1-a*b**j
    return r
def F(n,k,q):
    num=(1-q**(8*k+4))*(1-q**(4*n))**4*(1-q**(4*n-2))*q**(2*n*n-4*k)*(1-q**(4*n-4*k))**2*P(q**4,q**4,2*n)*P(q,q**2,n)**4*P(q**(1-4*k),q**2,n)**2*P(q**(4*k+1),q**2,n)**2
    den=(1-q**(4*k))**2*(1-q**(8*n))*(1-q**(-4*k+2*n-3))**2*(1-q**(-4*k+2*n-1))**2*P(q**2,q**2,2*n)**2*P(q**4,q**4,n)**2*P(q**(4-4*k),q**4,n)**2*P(q**(4*k+4),q**4,n)**2
    return num/den
def G(n,k,q):
    br=(q**(4*k+2*n+1)+q**(4*k+4*n)-2*q**(4*k+6*n+1)-2*q**(8*k+6*n+1)+q**(4*k+8*n+2)+q**(4*k+10*n+1)+q**(4*k+12*n+2)+q**(4*k)-2*q**(6*n+1))
    fac=q**(-4*k-2)*(1-q**(6*n+1))*(q**(4*k+1)-q**(2*n))**2*(q**(4*k+3)-q**(2*n))**2*br/((1-q**(8*k+4))*(1-q**(4*n))**3*(q**(4*n)-q**2)*(q**(2*n+1)+1)*(q**(4*k)-q**(4*n))**2)
    return F(n,k,q)*fac
q=mpf('0.6')
for n in [1,2,3]:
  for k in [mpf('0.3'),mpf('1.7')]:
    print(n,k, mp.nstr(F(n+1,k,q)-F(n,k,q)-(G(n,k+1,q)-G(n,k,q)),5), mp.nstr(F(n,k+1,q)-F(n,k,q)-(G(n+1,k,q)-G(n,k,q)),5))
