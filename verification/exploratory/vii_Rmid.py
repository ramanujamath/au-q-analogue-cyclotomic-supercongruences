import sympy as sp
q,x=sp.symbols('q x')
X=(1+x)**2; B=(1+x)/q
D=-q*B**2*X**2+q**2*B*X**4+q*B*X**3-2*q*B*X**2+q*B*X+B-q*X**2
D=sp.expand(D)
print('D(0)=',sp.simplify(D.subs(x,0)))
D1=sp.expand(sp.cancel(D/x))
print('D1(0)=',sp.factor(D1.subs(x,0)))
R=-B*(X-B)*(1+q*B)*(1-X)**3*(1+X)*(1+q*X)/(q*(X/q-B)**2*D)
Rs=sp.series(R/x**2,x,0,3).removeO()
for j in range(3):
    print('coef x^%d of R/x^2:'%j, sp.factor(sp.simplify(Rs.coeff(x,j))))
