from mpmath import mp, mpf, mpc, qp
mp.dps=40
def P(a,b,n): return qp(a,b,n)
def Pi(a,b): return qp(a,b)
def term(n,q,B,C,D):   # B=q^b, C=q^c, D=q^d
    Pn=(1+B*C*D**2*q**(4*n)*(1-q**2)-q**(1+6*n)*D*(B+C)*(B*C+D**2+B**2*C**2*D**2+B*C*D**4)
        +q**(2+8*n)*B*C*D**2*(1+B**2*C**2+D**4+B**2*D**2+B*C*D**2+C**2*D**2+B**2*C**2*D**4)
        -q**(3+14*n)*B**2*C**2*D**5*(B+C)*(B*C+D**2+B**2*C**2*D**2+B*C*D**4)
        +q**(2+12*n)*B**2*C**2*D**4*(1+B**2*C**2+D**4+B**2*D**2+B*C*D**2+C**2*D**2+B**2*C**2*D**4)
        -q**(2+16*n)*B**4*C**4*D**8*(1-q**2)+q**(4+20*n)*B**5*C**5*D**10)
    num=q**(2*n*n)*(B*C*D**2)**n*Pn
    for x in [q*B/D,q*C/D,q*D/B,q*D/C,q*B**2*C*D,q*B*C**2*D,q*B*D**3,q*C*D**3]: num*=P(x,q**2,n)
    num*=P(q**4*B**2*C**2*D**4,q**4,2*n)
    den=(1-q**(2+4*n)*B*C*D**2)*(1+q**(4*n)*B*C*D**2)*P(q**2*B*C*D**2,q**2,2*n)**2
    for x in [q**4,q**4*B**2*C**2,q**4*B**2*D**2,q**4*B**2*C**2*D**4,q**4*C**2*D**2,q**4*D**4]: den*=P(x,q**4,n)
    return num/den
def rhs(q,B,C,D):
    num=Pi(q**2*B**2*C**2,q**4)*Pi(q**2*C**4,q**4)*Pi(q**4*C**4,q**4)
    for x in [q*B**2*C*D,q*B*C**2*D,q*B*D**3,q*C*D**3]: num*=Pi(x,q**2)
    den=Pi(q**2*B**2*C**2,q**2)*Pi(q**2*C**4,q**2)*Pi(q**2*B*C*D**2,q**2)**2
    for x in [q**4*B**2*D**2,q**4*C**2*D**2,q**4*D**4]: den*=Pi(x,q**4)
    return num/den
q=mpf('0.5')
for (B,C,D) in [(1,1,1),(mpf('1.3'),mpf('0.8'),mpf('1.1')),(mpf('0.7'),mpf('1.2'),mpf('0.9'))]:
    s=sum(term(n,q,B,C,D) for n in range(60))
    print(B,C,D, mp.nstr(s-rhs(q,B,C,D),5))
from checkq import xvii
print('reduces to XVII:', mp.nstr(sum(term(n,q,1,1,1) for n in range(60))-xvii(q),5))
