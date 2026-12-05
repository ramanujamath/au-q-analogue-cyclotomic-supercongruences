import sympy as sp
q=sp.symbols('q')
for n in [7,9,11]:
    m=(n-1)//2
    for k in [m, 0, 1]:
        B=q**(2*k); X=q**(2*n)
        D=-q*B**2*X**2+q**2*B*X**4+q*B*X**3-2*q*B*X**2+q*B*X+B-q*X**2
        print('n=',n,'k=',k, sp.factor(D) if k==m else sp.factor_list(sp.expand(D))[1][:3])
