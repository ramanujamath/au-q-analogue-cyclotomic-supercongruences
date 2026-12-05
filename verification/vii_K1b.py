from vii_Kcheck import *
for c in [1,3,5,7]:
    d=Kcheck(c,0,1)
    n=NN
    se=d['sign_exp']; E=d['E']
    # zeta^E with E = n^2 + n/2 + 7/2 = n^2 + (n+1)/2 + 3 -> w z^3
    K=sp.Rational(1,2)*(-1)**int(se)*ww*zz**3*d['locfac']*d['Plead']/d['Dlead']
    g=ww**3*(1+zz**3)/(1-zz**3)**2
    print('k=1 c=',c,' E=',E,' K/(1/2 g) with w^2=z:',sp.simplify((K/(sp.Rational(1,2)*g)).subs(ww**2,zz)))
