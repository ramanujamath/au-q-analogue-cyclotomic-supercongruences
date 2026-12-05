import sympy as sp
from vii_wz import tB_ratio, ratioRHS, Rform, S
q,B,x=sp.symbols('q B x')
from vii_cert import q as q0, B as B0
# F(n,k+1)/F(n,k) = tB_ratio(x,B)*ratioRHS  (formal, x=q^n) ; at q^n -> 1: x -> 1 (x^2 = q^{2n} -> 1)
Fr_=sp.factor(sp.together((tB_ratio(x,B0)*ratioRHS).subs(x,1)))
# R leading coefficient: replace X=x^2 by (1+t)^2 -> leading in t
tt=sp.symbols('tt')
def Rlead(Bv):
    xv=sp.sqrt(1+tt)  # x^2 = 1+tt  => X = 1+tt... careful: X = x^2 = q^{2n} = (1+xi)^2 ; use X=1+tt directly
    Xv=1+tt
    D=-q0*Bv**2*Xv**2+q0**2*Bv*Xv**4+q0*Bv*Xv**3-2*q0*Bv*Xv**2+q0*Bv*Xv+Bv-q0*Xv**2
    Rv=S*Bv*(Xv-Bv)*(1+q0*Bv)*(1-Xv)**3*(1+Xv)*(1+q0*Xv)/(q0*(Xv/q0-Bv)**2*D)
    return sp.limit(Rv/tt**3,tt,0)
RL=sp.factor(Rlead(B0)); RL2=sp.factor(Rlead(B0*q0**2))
Psi=sp.factor(sp.together(RL2/RL*Fr_))
print('R leading:',RL)
print('Psi(B) = K_{k+1}/K_k =',Psi)
