import sympy as sp
q,B,X=sp.symbols('q B X')
def poch(a,step,n):
    r=sp.Integer(1)
    for j in range(n): r*= (1-a*step**j)
    return r
def term(n,Bv):
    C=1/Bv
    P=1 - q**(1+4*n)*(q+Bv+C+2) + q**(1+6*n)*(2*q+q*Bv+q*C+1) - q**(3+10*n)
    num=(-1)**n*q**(n*n)*P*poch(q/Bv,q**2,n)**2*poch(q*Bv,q**2,n)**2*poch(q,q**2,n)**2
    den=(1-q**(2+4*n))*poch(q**2,q**2,2*n)*poch(q**2,q**2,n)**2*poch(q**2/Bv,q**2,n)*poch(q**2*Bv,q**2,n)
    return num/den
# RHS(k) = (qB, q/B, q, q; q^2)_inf / (q^2, q^2, q^2/B, q^2 B; q^2)_inf
# RHS(k)/RHS(k+1), B->q^2 B:
# (qB)_inf/(q^3B)_inf = (1-qB); (q/B)_inf/(q^{-1}/B)_inf = 1/(1-q^{-1}/B);
# den: (q^2/B)_inf/(1/B)_inf = 1/(1-1/B) ; (q^2B)_inf/(q^4B)_inf = (1-q^2B)
ratioRHS = (1-q*B)/(1-1/(q*B)) / ( (1/(1-1/B)) * (1-q**2*B) )   # RHS(k)/RHS(k+1)
f0ratio = sp.simplify(term(0,B*q**2)/term(0,B)*ratioRHS)   # f(0,k+1)/f(0,k)
def rho(j): return sp.together(term(j,B)/term(0,B))
def sig(j): return sp.together(f0ratio*term(j,B*q**2)/term(0,B*q**2))
acc=0
for n in range(1,5):
    acc=sp.together(acc+sig(n-1)-rho(n-1))
    Rn=sp.factor(sp.together(acc/rho(n)))
    print('n=',n,' R(n,k)=',Rn); print()
