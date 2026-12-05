from qtools import *
import sys
ONE=Z([1])
def P_(x,step,n):
    r=Fr(ONE)
    for j in range(n): r=r*(Fr(ONE)-x*Fr(q**(step*j)))
    return r
def C(v): return Fr(Z([v.p if hasattr(v,'p') else v]), Z([v.q if hasattr(v,'q') else 1]))
def termBCD(k,B,C_,D):
    Qk=lambda e: Fr(q**e)
    BC=B*C_; one=Fr(ONE)
    S1=(B+C_)*(BC+D*D+BC*BC*D*D+BC*D*D*D*D)
    S2=(one+BC*BC+D*D*D*D+B*B*D*D+BC*D*D+C_*C_*D*D+BC*BC*D*D*D*D)
    w=BC*D*D
    Pn=(one+w*Qk(4*k)*Fr(ONE-q**2)-Qk(1+6*k)*D*S1+Qk(2+8*k)*w*S2
        -Qk(3+14*k)*BC*BC*D*D*D*D*D*S1+Qk(2+12*k)*w*w*S2-Qk(2+16*k)*w*w*w*w*Fr(ONE-q**2)+Qk(4+20*k)*w*w*w*w*w)
    num=Qk(2*k*k)*Pn
    for _ in range(k): num=num*w
    Bi=Fr(B.d,B.n); Ci=Fr(C_.d,C_.n); Di=Fr(D.d,D.n)
    for x in [Fr(q)*B*Di,Fr(q)*C_*Di,Fr(q)*D*Bi,Fr(q)*D*Ci,Fr(q)*B*B*C_*D,Fr(q)*B*C_*C_*D,Fr(q)*B*D*D*D,Fr(q)*C_*D*D*D]:
        num=num*P_(x,2,k)
    num=num*P_(Qk(4)*w*w,4,2*k)
    den=(one-Qk(2+4*k)*w)*(one+Qk(4*k)*w)*P_(Qk(2)*w,2,2*k)*P_(Qk(2)*w,2,2*k)
    for x in [Qk(4),Qk(4)*BC*BC,Qk(4)*B*B*D*D,Qk(4)*w*w,Qk(4)*C_*C_*D*D,Qk(4)*D*D*D*D]:
        den=den*P_(x,4,k)
    return num*Fr(den.d,den.n)
def Sbcd(N,B,C_,D):
    s=Fr(Z([0]))
    for k in range(N): s=s+termBCD(k,B,C_,D)
    return s
if __name__=='__main__':
    import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        from xvii_trunc import term17
    one=Fr(ONE)
    for k in range(4): assert (termBCD(k,one,one,one)-term17(k)).n==0
    print('reduces to XVII ok')
    for n in [5,7,11]:
        f=Z.cyclotomic(n); m=(n-1)//2
        a=Fr(Z([2])); d=Fr(Z([3]))
        s=Sbcd(m+1,a,Fr(ONE,Z([2])),d)
        print('n=',n,' generic (a=2,delta=3) ord_Phi S_half =',phiadic(s,f)[0])
        # zeros: a = delta*q^n
        for name,A in [('a=d q^n',d*Fr(q**n)),('a=d^3 q^n',d*d*d*Fr(q**n)),('a=q^-n/d',Fr(ONE,Z([3])*q**n)),('a=q^-n/d^3',Fr(ONE,Z([27])*q**n))]:
            s=Sbcd(m+1,A,Fr(A.d,A.n),d)
            print('    ',name,' S==0:',s.n==0)
        sys.stdout.flush()
