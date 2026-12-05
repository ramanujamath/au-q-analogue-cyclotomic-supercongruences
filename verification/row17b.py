from row17 import *
def common(n,k):
    # factors of Fhat except om(4n)^4, om(4n-2), om(4n-4k)^2, om(8n)
    num = om(8*k+4)*mono(2*n*n-4*k)*prodom(4,4,2*n)*pow_(prodom(1,2,n),4)*pow_(prodom(1-4*k,2,n),2)*pow_(prodom(4*k+1,2,n),2)
    den = pow_(om(-4*k+2*n-3),2)*pow_(om(-4*k+2*n-1),2)*pow_(prodom(2,2,2*n),2)*pow_(prodom(4,4,n),2)
    reg = mono(4*k*k-4*k)*inv(pow_(prodom(4,4,n+k),2)*pow_(prodom(4,4,n-k),2))
    return num*inv(den)*reg
def Fhat2(n,k):
    if k>n or k<0 or n==0: return Fr(Z([0]))
    return common(n,k)*pow_(om(4*n),3)*inv(Fr(ONE+q**(4*n)))*om(4*n-2)*pow_(om(4*n-4*k),2)
def Ghat2(n,k):
    if k>n or k<0: return Fr(Z([0]))
    br=(q**(4*k+2*n+1)+q**(4*k+4*n)-2*q**(4*k+6*n+1)-2*q**(8*k+6*n+1)+q**(4*k+8*n+2)+q**(4*k+10*n+1)+q**(4*k+12*n+2)+q**(4*k)-2*q**(6*n+1))
    # F*Gfac: om(4n)^4/(om(8n) om(4n)^3) = 1/(1+q^{4n});  om(4n-2)/(q^{4n}-q^2) = -q^{-2};  om(4n-4k)^2/(q^{4k}-q^{4n})^2 = q^{-8k}
    extra = mono(-4*k-2)*om(6*n+1)*Fr((q**(4*k+1)-q**(2*n))**2*(q**(4*k+3)-q**(2*n))**2*br)*inv(om(8*k+4))*inv(Fr(q**(2*n+1)+1))
    return common(n,k)*inv(Fr(ONE+q**(4*n)))*Fr(Z([-1]))*mono(-2)*mono(-8*k)*extra
for n in range(0,4):
    for k in range(0,4):
        d=Fhat2(n+1,k)-Fhat2(n,k)-(Ghat2(n,k+1)-Ghat2(n,k))
        print('WZ',n,k,'ok' if d.n==0 else 'FAIL')
for n in range(0,4):
    r=Ghat2(n,0)*inv(term17(n)); print('Ghat(n,0)/T_n =',r.n,'/',r.d)
