from blocks import *
from fractions import Fraction as Fr_
import sys
badL23=[]; badL1=[]
for n in range(7,2002,2):
    k1,k2=special_ks(n)
    r1=check(n,k1,Fr_(-1,8)); r2=check(n,k2,Fr_(9,8))
    if not(r1[0] and r2[0]): badL23.append((n,r1,r2))
    if n<=801:
        m=(n-1)//2
        for k in range(n):
            a=normalize(*blocks_Fhat(n,k)); v=sum(vv for e,vv in a[0].items() if e%n==0)
            need = 3 if k in (k1,k2) else (6 if k==m else 5)
            if v!=need: badL1.append((n,k,v)); break
print('L2/L3 failures n<=2001:',len(badL23),badL23[:3])
print('L1 failures n<=801:',len(badL1),badL1[:3])
