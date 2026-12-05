import phi7, order3, blocks
from fractions import Fraction as F
# perturbation 1: scale R by (1+tiny change in exponent) -> change mono of R
orig=blocks.blocks_R
def badR(n):
    a,b,c,d=orig(n); return a,b,c+1,d
phi7.blocks_R=badR; order3.blocks_R=badR
print('perturbed R (extra q):',phi7.phi7_check(13), phi7.phi7_check(17))
phi7.blocks_R=orig; order3.blocks_R=orig
# perturbation 2: drop one generic term (k=0) by monkeypatching range
origF=phi7.blocks_Fhat
def badF(N,k):
    a,b,c,d=origF(N,k)
    if k==1: return a,b,c+N*N*0+((2*N-1)//2)*0+1,d   # multiply generic k=1 by q
    return a,b,c,d
phi7.blocks_Fhat=badF
print('perturbed generic term:',phi7.phi7_check(13), phi7.phi7_check(17))
phi7.blocks_Fhat=origF
import time; t=time.time(); bad=[]
for n in range(7,302,2):
    r=phi7.phi7_check(n)
    if r!='ok': bad.append((n,r))
print('Phi^7 pairwise check failures, odd n in [7,301]:',bad,' time',round(time.time()-t))
