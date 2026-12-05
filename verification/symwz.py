import sympy as sp
q,x,y=sp.symbols('q x y',positive=True)   # x=q^n, y=q^k
def Fn_ratio(x,y):   # F(n+1,k)/F(n,k)
    X=x; Y=y
    r = ((1-q**4*X**4)**4*(1-q**2*X**4)*(1-X**8)) / ((1-X**4)**4*(1-q**-2*X**4)*(1-q**8*X**8))   # (1-q^{4n})^4(1-q^{4n-2})/(1-q^{8n})
    r *= q**(4*sp.log(X,q)*0)  # placeholder, handled below
    return r
# do it carefully with explicit factor lists
def F_ratio_n(X,Y):
    r = (1-q**4*X**4)**4/(1-X**4)**4 * (1-q**2*X**4)/(1-q**-2*X**4) * (1-X**8)/(1-q**8*X**8)
    r *= q**2*X**4                                   # q^{2(n+1)^2-2n^2}=q^{4n+2}
    r *= ((1-q**4*X**4/Y**4)/(1-X**4/Y**4))**2
    r *= ((1-q**-3*X**2/Y**4)/(1-q**-1*X**2/Y**4))**2 * ((1-q**-1*X**2/Y**4)/(1-q*X**2/Y**4))**2
    r *= (1-q**4*X**8)*(1-q**8*X**8)*(1-q*X**2)**4 / ((1-q**2*X**4)**2*(1-q**4*X**4)**2*(1-q**4*X**4)**2)
    r *= (1-q*X**2/Y**4)**2*(1-q*Y**4*X**2)**2/((1-q**4*X**4/Y**4)**2*(1-q**4*Y**4*X**4)**2)
    return r
def F_ratio_k(X,Y):  # F(n,k+1)/F(n,k)
    r = (1-q**12*Y**8)/(1-q**4*Y**8) * ((1-Y**4)/(1-q**4*Y**4))**2
    r *= q**-4
    r *= ((1-X**4/(q**4*Y**4))/(1-X**4/Y**4))**2
    r *= ((1-q**-3*X**2/Y**4)/(1-q**-7*X**2/Y**4))**2 * ((1-q**-1*X**2/Y**4)/(1-q**-5*X**2/Y**4))**2
    # (q^{1-4k};q^2)_n -> k+1: (q^{-3-4k};q^2)_n / (q^{1-4k};q^2)_n = (1-q^{-3}/Y^4)/(1-q^{-3}X^2/Y^4)
    r *= ((1-q**-3/Y**4)*(1-q**-1/Y**4)/((1-q**-3*X**2/Y**4)*(1-q**-1*X**2/Y**4)))**2
    r *= ((1-q*Y**4*X**2)*(1-q**3*Y**4*X**2)/((1-q*Y**4)*(1-q**3*Y**4)))**2
    # denominators (q^{4-4k};q^4)_n^2 (q^{4k+4};q^4)_n^2
    r /= ((1-Y**-4)/(1-X**4/Y**4))**2
    r /= ((1-q**4*Y**4*X**4)/(1-q**4*Y**4))**2
    return r
def R(X,Y):  # G/F
    br=(q*Y**4*X**2+Y**4*X**4-2*q*Y**4*X**6-2*q*Y**8*X**6+q**2*Y**4*X**8+q*Y**4*X**10+q**2*Y**4*X**12+Y**4-2*q*X**6)
    return q**-2/Y**4*(1-q*X**6)*(q*Y**4-X**2)**2*(q**3*Y**4-X**2)**2*br/((1-q**4*Y**8)*(1-X**4)**3*(X**4-q**2)*(q*X**2+1)*(Y**4-X**4)**2)
# WZ: F(n+1,k)/F - 1 = R(n,k+1)*F(n,k+1)/F - R(n,k)
lhs=F_ratio_n(x,y)-1
rhs=R(x,q*y)*F_ratio_k(x,y)-R(x,y)
num=sp.numer(sp.together(lhs-rhs))
print('numerator after expansion is zero:', sp.expand(num)==0)
