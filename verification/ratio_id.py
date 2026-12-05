import sympy as sp
import symwz as S
z,Y=sp.symbols('z Y')
q,x,y=S.q,S.x,S.y
Rk=S.F_ratio_k(x,y)            # F(n,k+1)/F(n,k) in q, x=q^N, y=q^k
# substitute q->z, x^2 -> z : x = sqrt(z) formally; Rk only has even powers of x? check
Rk=sp.together(Rk)
num,den=sp.fraction(Rk)
xs=sp.Poly(num,x).monoms()+sp.Poly(den,x).monoms()
print('x powers all even:',all(m[0]%2==0 for m in xs))
w=sp.Symbol('w')   # w = x^2
Rz=sp.together(Rk.subs(x,sp.sqrt(w))).subs({w:z, q:z, y:Y})
Rz=sp.factor(Rz)
yk=z**2*Y**4
for a in range(-2,5):
    T=lambda yy: yy**a*(1+yy)/(1-yy)**3
    target=T(yk*z**4)/T(yk)
    d=sp.simplify(sp.together(Rz/target))
    print('a=',a,' ratio/target =',sp.factor(d))
