from mpmath import mp, mpf, rf, factorial
mp.dps=30
from checkq import P
def T17(k,q):
    return q**(2*k*k)*(1-q**(6*k+1))*(1+q**(4*k)+q**(2*k+1)-6*q**(6*k+1)+q**(8*k+2)+q**(10*k+1)+q**(12*k+2))*P(q**4,q**4,2*k)*P(q,q**2,k)**8/((q**(4*k)+1)*(q**(2*k+1)+1)*P(q**2,q**2,2*k)**2*P(q**4,q**4,k)**6)
def T7(k,q):
    return (-1)**k*q**(k*k)*(q**(2*k+1)-4*q**(4*k+1)+q**(6*k+1)+q**(8*k+2)+1)*P(q,q**2,k)**6/((q**(2*k+1)+1)*P(q**2,q**2,2*k)*P(q**2,q**2,k)**4)
h=mpf(1)/2
for k in range(4):
    q=1-mpf('1e-12')
    t17=rf(h,k)**7/factorial(k)**7*(6*k+1)*(28*k*k+8*k+1)/64**k
    t7=(-1)**k*rf(h,k)**5/factorial(k)**5*(20*k*k+8*k+1)/4**k
    print(k, mp.nstr(T17(k,q)/(1-q)**3/(t17/2),12), mp.nstr(T7(k,q)/(1-q)**2/(t7/2),12))
