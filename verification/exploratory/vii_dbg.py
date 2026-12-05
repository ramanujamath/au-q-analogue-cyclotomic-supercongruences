from order3 import ratio_logs, F
from vii_midblocks import mid_blocks
import cmath, sympy as sp
n=13
num,den,mono,sign=mid_blocks(n)
V,rat,C,mono2,P,const=ratio_logs(num,den,mono,sign,[],[],0,1,n)
z=cmath.exp(2j*cmath.pi/n)
def evalP(Pj,cj):
    s=complex(cj)
    for r,poly in Pj.items():
        h=z**r/(1-z**r)
        for d,c in poly.items(): s+=complex(c)*h**d
    return s
b1_blocks=evalP(P[1],const[1]); b2_blocks=evalP(P[2],const[2])
# Q numeric
from vii_midcheck import Q_expansion, zz, NN
Q0,L1,L2=Q_expansion()
L1v=complex(L1.subs({zz:z,NN:n})); L2v=complex(L2.subs({zz:z,NN:n}))
print('V=',V,' b1 blocks=',b1_blocks,' L1 Q=',L1v,' total b1=',b1_blocks+L1v)
print('b2 total=',b2_blocks+L2v,' target',-5*(n*n-1)/24)
