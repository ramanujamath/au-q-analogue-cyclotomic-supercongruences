from order3 import ratio_logs
from vii_midblocks import mid_blocks
import cmath
from vii_midcheck import *
n=21; c=5; tv=2
num,den,mono,sign=mid_blocks(n)
V,rat,C,mono2,P,const=ratio_logs(num,den,mono,sign,[],[],0,1,n)
z=cmath.exp(2j*cmath.pi/n)
print('numeric const[1] (multiples+mono only):',float(const[1]))
# symbolic consts pieces
pieces,mults,monoS,signexp=analyse(c,mid_sym_blocks(),0)
monoS+= (8*t+c)**2+((8*t+c)-1)/2
print('mono numeric',mono2,' symbolic',monoS.subs(t,tv))
mults=list(mults)+[(2*(8*t+c),1),((8*t+c),-1)]
S_=sp.Symbol('S')
mc=mult_coeffs(S_)
sm=sum(mu*mc[1].subs(S_,s) for s,mu in mults)
print('mults symbolic:',[(sp.simplify(s.subs(t,tv)) if hasattr(s,'subs') else s,mu) for s,mu in mults])
# numeric multiples
from collections import Counter
mm=Counter()
for e,s in [(e,1) for e in num]+[(e,-1) for e in den]:
    if e%n==0: mm[abs(e)//n]+=s
print('mults numeric:',{k:v for k,v in mm.items() if v})
