from qtools import *
import sys
ONE=Z([1])
def mono(e): return Fr(q**e,ONE) if e>=0 else Fr(ONE,q**(-e))
def om(e): return Fr(ONE-q**e,ONE) if e>=0 else Fr(-(ONE-q**(-e)), q**(-e))
def P_(a,step,n):
    r=Fr(ONE)
    for j in range(n): r=r*om(a+step*j)
    return r
def inv(x): return Fr(x.d,x.n)
def Pt(n,k):
    # 1 - q^{1+4n}(q+B+1/B+2) + q^{1+6n}(2q+qB+q/B+1) - q^{3+10n}, B=q^{2k}
    s=Fr(ONE)
    s=s+Fr(Z([-1]))*(mono(2+4*n)+mono(1+4*n+2*k)+mono(1+4*n-2*k)+Fr(Z([2]))*mono(1+4*n))
    s=s+Fr(Z([2]))*mono(2+6*n)+mono(2+6*n+2*k)+mono(2+6*n-2*k)+mono(1+6*n)
    s=s+Fr(Z([-1]))*mono(3+10*n)
    return s
def Fvii(n,k):
    """regularized F(n,k)=RHS(0) f(n,k), integer 0<=k; zero for n<k"""
    if n<k: return Fr(Z([0]))
    num=Fr(Z([(-1)**n]))*mono(n*n)*Pt(n,k)
    num=num*P_(1-2*k,2,n)*P_(1-2*k,2,n)*P_(1+2*k,2,n)*P_(1+2*k,2,n)*P_(1,2,n)*P_(1,2,n)
    den=om(2+4*n)*P_(2,2,2*n)*P_(2,2,n)*P_(2,2,n)*P_(2+2*k,2,n)
    extra=P_(1,2,k)*inv(P_(1-2*k,2,k))*inv(P_(2,2,k))*inv(P_(2,2,n-k))
    return num*inv(den)*extra
def Rvii(n,k):
    X=2*n; Bk=2*k
    # R = -B(X-B)(1+qB)(1-X)^3(1+X)(1+qX)/(q (X/q-B)^2 D)
    Bq=mono(Bk); Xq=mono(X)
    one=Fr(ONE); qq=mono(1)
    D=Fr(Z([-1]))*qq*Bq*Bq*Xq*Xq+mono(2)*Bq*Xq*Xq*Xq*Xq+qq*Bq*Xq*Xq*Xq+Fr(Z([-2]))*qq*Bq*Xq*Xq+qq*Bq*Xq+Bq+Fr(Z([-1]))*qq*Xq*Xq
    num=Fr(Z([-1]))*Bq*(Xq-Bq)*(one+qq*Bq)*(one-Xq)*(one-Xq)*(one-Xq)*(one+Xq)*(one+qq*Xq)
    den=qq*(Xq*inv(qq)-Bq)*(Xq*inv(qq)-Bq)*D
    return num*inv(den)
def Tvii(n):
    return Fvii(n,0)
if __name__=='__main__':
    import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        from fit import term7
    for n in range(4): assert (Tvii(n)-term7(n)).n==0
    print('F(n,0) = Au VII term: ok')
    for N in range(1,7):
        S=Fr(Z([0]))
        for j in range(N): S=S+term7(j)
        row=Fr(Z([0]))
        for k in range(N): row=row+Rvii(N,k)*Fvii(N,k)
        print('N=',N,' row identity S_N = -sum R F :', (S+row).n==0)
