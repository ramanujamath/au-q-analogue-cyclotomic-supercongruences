from qtools import *
import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from xvii_trunc import term17
ONE=Z([1])
def mono(e): return Fr(q**e,ONE) if e>=0 else Fr(ONE,q**(-e))
def om(e):  # 1 - q^e
    return Fr(ONE-q**e,ONE) if e>=0 else Fr(-(ONE-q**(-e)), q**(-e))
def prodom(a,step,n):
    r=Fr(ONE)
    for j in range(n): r=r*om(a+step*j)
    return r
def inv(x): return Fr(x.d,x.n)
def pow_(x,m):
    r=Fr(ONE)
    for _ in range(m): r=r*x
    return r
def Fhat(n,k):
    # F with factor 1/[(1-q^{4k})^2 (q^{4+4k};q^4)_n^2 (q^{4-4k};q^4)_n^2] replaced by q^{4k^2-4k}/[(q^4;q^4)_{n+k}^2 (q^4;q^4)_{n-k}^2]
    if k>n or n+k<0: return Fr(Z([0]))
    num = om(8*k+4)*pow_(om(4*n),4)*om(4*n-2)*mono(2*n*n-4*k)*pow_(om(4*n-4*k),2)*prodom(4,4,2*n)*pow_(prodom(1,2,n),4)*pow_(prodom(1-4*k,2,n),2)*pow_(prodom(4*k+1,2,n),2)
    den = om(8*n)*pow_(om(-4*k+2*n-3),2)*pow_(om(-4*k+2*n-1),2)*pow_(prodom(2,2,2*n),2)*pow_(prodom(4,4,n),2)
    reg = mono(4*k*k-4*k)*inv(pow_(prodom(4,4,n+k),2)*pow_(prodom(4,4,n-k),2))
    return num*inv(den)*reg
def Gfac(n,k):
    br=(q**(4*k+2*n+1)+q**(4*k+4*n)-2*q**(4*k+6*n+1)-2*q**(8*k+6*n+1)+q**(4*k+8*n+2)+q**(4*k+10*n+1)+q**(4*k+12*n+2)+q**(4*k)-2*q**(6*n+1))
    num=mono(-4*k-2)*om(6*n+1)*Fr((q**(4*k+1)-q**(2*n))**2*(q**(4*k+3)-q**(2*n))**2*br)
    den=om(8*k+4)*pow_(om(4*n),3)*Fr(q**(4*n)-q**2)*Fr(q**(2*n+1)+1)*Fr((q**(4*k)-q**(4*n))**2)
    return num*inv(den)
def Ghat(n,k):
    if k>n: return Fr(Z([0]))
    return Fhat(n,k)*Gfac(n,k)
if __name__=='__main__':
    # check WZ at integer points and ratio Ghat(n,0)/T_n
    for n in range(0,4):
        for k in range(0,4):
            d=Fhat(n+1,k)-Fhat(n,k)-(Ghat(n,k+1)-Ghat(n,k))
            assert d.n==0, (n,k)
    print('WZ ok on grid')
    for n in range(1,4):
        r=Ghat(n,0)*inv(term17(n)); print('Ghat(n,0)/T_n =',r.n,'/',r.d)
