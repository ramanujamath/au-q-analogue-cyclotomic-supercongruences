import sympy as sp
from vii_cert import term, q, B, poch
x=sp.symbols('x')   # x = q^n
X=x**2
def Rform(xv,Bv,sgn):
    Xv=xv**2
    D=-q*Bv**2*Xv**2+q**2*Bv*Xv**4+q*Bv*Xv**3-2*q*Bv*Xv**2+q*Bv*Xv+Bv-q*Xv**2
    return sgn*Bv*(Xv-Bv)*(1+q*Bv)*(1-Xv)**3*(1+Xv)*(1+q*Xv)/(q*(Xv/q-Bv)**2*D)
# sign from n=1 computed value
from vii_cert import rho, sig
R1=sp.together((sig(0)-rho(0))/rho(1))
for sgn in (1,-1):
    if sp.simplify(R1-Rform(q,B,sgn))==0: S=sgn; print('sign',sgn)
# symbolic WZ check with x=q^n: need f(n+1,k)/f(n,k) and f(n,k+1)/f(n,k) as rational in q,x,B
def Pt(xv,Bv):
    C=1/Bv
    return 1 - q*xv**4*(q+Bv+C+2) + q*xv**6*(2*q+q*Bv+q*C+1) - q**3*xv**10
# term(n+1)/term(n):
def tn_ratio(xv,Bv):
    r=-q**(2)*xv**2/q  # q^{(n+1)^2-n^2} = q^{2n+1}
    r=-q*xv**2
    r*= Pt(xv*q,Bv)/Pt(xv,Bv)
    r*= ((1-q/Bv*xv**2)*(1-q*Bv*xv**2)*(1-q*xv**2))**2
    r*= (1-q**2*xv**4)/(1-q**6*xv**4)
    r/= (1-q**2*xv**4)*(1-q**4*xv**4)       # (q^2;q^2)_{2n} -> 2n+2
    r/= (1-q**2*xv**2)**2*(1-q**2/Bv*xv**2)*(1-q**2*Bv*xv**2)
    return r
# f(n,k+1)/f(n,k) = [term(n,qB)/term(n,B)] * RHS(k)/RHS(k+1)
from vii_cert import ratioRHS
def tB_ratio(xv,Bv):
    # term(n, q^2 B)/term(n,B): pochhammers in B over length n expressed via x
    B2=Bv*q**2
    r=Pt(xv,B2)/Pt(xv,Bv)
    # (q/B;q^2)_n -> (q^{-1}/B;q^2)_n : ratio (1-q^{-1}/B)/(1-q^{-1}x^2/B)
    r*=((1-1/(q*Bv))/(1-xv**2/(q*Bv)))**2
    # (qB;q^2)_n -> (q^3B): (1-q^{1}B x^2)/(1-qB)
    r*=((1-q*Bv*xv**2)/(1-q*Bv))**2
    # den (q^2/B)_n -> (1/B)_n : divide by (1-1/B)/(1-x^2/B)
    r/= (1-1/Bv)/(1-xv**2/Bv)
    # den (q^2B)_n -> (q^4B)_n : divide by (1-q^2 B x^2)/(1-q^2B)
    r/= (1-q**2*Bv*xv**2)/(1-q**2*Bv)
    return r
# numeric sanity of ratio functions
nn=3
chk1=sp.simplify(term(nn+1,B)/term(nn,B) - tn_ratio(q**nn,B))
chk2=sp.simplify(term(nn,B*q**2)/term(nn,B) - tB_ratio(q**nn,B))
print('ratio sanity:',chk1==0,chk2==0)
lhs=tB_ratio(x,B)*ratioRHS - 1
rhs=Rform(x*q,B,S)*tn_ratio(x,B) - Rform(x,B,S)
num=sp.numer(sp.together(lhs-rhs))
print('WZ identity (symbolic in q, x=q^n, B=q^{2k}):', sp.expand(num)==0)
