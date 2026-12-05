from qtools import *
from flint import fmpq_poly as Q, fmpq
import sys
# exact term with B=a, C=1/a, D=1, a a fixed rational OR a = q^e (Laurent monomial)
ONE=Z([1])
def P_(xnum,xden,step,n):
    # prod (1 - x q^{step j}) where x = xnum/xden (Fr of polys)
    r=Fr(ONE)
    for j in range(n): r=r*Fr(xden-xnum*q**(step*j), xden)
    return r
def term_a(k, A):   # A is Fr representing a
    a=A; ai=Fr(A.d,A.n)
    one=Fr(ONE)
    B,C,D=a,ai,one
    def m(x,e): return x*Fr(q**e)
    BC=B*C  # =1
    Pn = Fr(ONE)
    # with B*C=1, D=1: P(n) simplifies; compute general anyway
    s=lambda x: x
    t1=Fr(q**(4*k)*(ONE-q**2))
    t2=Fr(q**(1+6*k))*(B+C)*Fr(Z([4]))   # (B C + D^2 + B^2C^2D^2 + BCD^4) = 4
    t3=Fr(q**(2+8*k))*(Fr(Z([4]))+a*a+ai*ai+Fr(ONE))   # 1+B2C2+D4+B2D2+BCD2+C2D2+B2C2D4 = 1+1+1+a^2+1+a^-2+1 = 5+a^2+a^-2
    t3=Fr(q**(2+8*k))*(Fr(Z([5]))+a*a+ai*ai)
    t4=Fr(q**(3+14*k))*(B+C)*Fr(Z([4]))
    t5=Fr(q**(2+12*k))*(Fr(Z([5]))+a*a+ai*ai)
    t6=Fr(q**(2+16*k)*(ONE-q**2))
    t7=Fr(q**(4+20*k))
    Pn=Fr(ONE)+t1-t2+t3-t4+t5-t6+t7
    num=Fr(q**(2*k*k))*Pn
    qa=a*Fr(q); qai=ai*Fr(q)
    for x in [qa,qai,qai,qa,qa,qai,qa,qai]: num=num*P_(x.n,x.d,2,k)
    num=num*P_(q**4,ONE,4,2*k)
    den=Fr(ONE-q**(2+4*k))*Fr(ONE+q**(4*k))*P_(q**2,ONE,2,2*k)*P_(q**2,ONE,2,2*k)
    for x in [Fr(q**4),Fr(q**4),a*a*Fr(q**4),Fr(q**4),ai*ai*Fr(q**4),Fr(q**4)]: den=den*P_(x.n,x.d,4,k)
    return num*Fr(den.d,den.n)
def Sa(N,A):
    s=Fr(Z([0]))
    for k in range(N): s=s+term_a(k,A)
    return s
if __name__=='__main__':
    import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        from xvii_trunc import term17
    # sanity a=1
    for k in range(4): assert (term_a(k,Fr(ONE))-term17(k)).n==0
    print('a=1 reduces to T_k: ok')
    # (1) vanishing at a=q^n and a=q^-n, to which order: substitute a=q^{n}*(1+t)? use a=q^n exactly, check S, and derivative via a = q^n + eps symbolic not available -> test with a = q^n: S==0 ?
    for n in [5,7,9,11]:
        for N in [(n+1)//2, n]:
            s1=Sa(N,Fr(q**n)); s2=Sa(N,Fr(ONE,q**n))
            print('n=',n,'N=',N,' S(q^n)==0:',s1.n==0,'  S(q^-n)==0:',s2.n==0)
    sys.stdout.flush()
