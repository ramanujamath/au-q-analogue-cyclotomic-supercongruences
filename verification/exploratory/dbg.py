import sympy as sp
from mpmath import mp, mpf
import symwz as S
from wz17 import F,G
mp.dps=30
qq=mpf('0.6'); n=2; k=mpf('0.3')
sub={S.q:qq, S.x:qq**n, S.y:qq**k}
f=lambda e: mpf(sp.N(e.subs(sub),30))
print('ratio n:', f(S.F_ratio_n(S.x,S.y)), F(n+1,k,qq)/F(n,k,qq))
print('ratio k:', f(S.F_ratio_k(S.x,S.y)), F(n,k+1,qq)/F(n,k,qq))
print('R:', f(S.R(S.x,S.y)), G(n,k,qq)/F(n,k,qq))
