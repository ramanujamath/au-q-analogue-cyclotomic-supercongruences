from flint import fmpq_poly as Q, fmpq
import sys
A=Q([0,1])  # variable a
class R:
    def __init__(s,n,d=Q([1])):
        g=n.gcd(d); s.n=n/g if g.degree()>0 else n; s.d=d/g if g.degree()>0 else d
        # normalize via exact division
    def __add__(s,o): return R(s.n*o.d+o.n*s.d, s.d*o.d)
    def __mul__(s,o): return R(s.n*o.n, s.d*o.d)
def c(x): return Q([x])
def termA(k,q):
    a=A
    Pn_num = None
    # build with denominators a^2 cleared: work with R
    ai=R(c(1),a)
    av=R(a)
    one=R(c(1))
    def sc(x): return R(c(x))
    t= one + sc(q**(4*k)*(1-q**2)) 
    BpC=av+ai
    t = t + R(c(-4*q**(1+6*k)))*BpC + R(c(q**(2+8*k)))*(sc(5)+av*av+ai*ai) + R(c(-4*q**(3+14*k)))*BpC + R(c(q**(2+12*k)))*(sc(5)+av*av+ai*ai) + sc(-q**(2+16*k)*(1-q**2)) + sc(q**(4+20*k))
    num = t*sc(q**(2*k*k))
    def poch(x, step, n):   # x is R
        r=one
        for j in range(n): r=r*(one+R(c(-q**(step*j)))*x)
        return r
    qa=R(c(q))*av; qai=R(c(q))*ai
    pa=poch(qa,2,k); pai=poch(qai,2,k)
    for _ in range(4): num=num*pa*pai
    num=num*poch(sc(q**4),4,2*k)
    den=sc((1-q**(2+4*k))*(1+q**(4*k)))*poch(sc(q**2),2,2*k)*poch(sc(q**2),2,2*k)
    den=den*poch(sc(q**4),4,k)**1 if False else den
    for x in [sc(q**4),sc(q**4),av*av*sc(q**4),sc(q**4),ai*ai*sc(q**4),sc(q**4)]: den=den*poch(x,4,k)
    return num*R(den.d,den.n)
def S(N,q):
    s=R(c(0))
    for k in range(N): s=s+termA(k,q)
    return s
def ordroot(P, r):
    v=0; lin=Q([-r,1])
    while True:
        qq,rem=divmod(P,lin)
        if rem!=0: return v
        P=qq; v+=1
q0=fmpq(3,7)
for n in [3,5,7,9]:
    for N in [(n+1)//2, n]:
        s=S(N,q0)
        r1=q0**n; r2=1/q0**n
        print('n=',n,'N=',N,' ord at a=q^n:',ordroot(s.n,r1),'(den',ordroot(s.d,r1),')  ord at a=q^-n:',ordroot(s.n,r2),'(den',ordroot(s.d,r2),')')
        sys.stdout.flush()
