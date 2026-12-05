from blocks import *
from fractions import Fraction as Fr_
for n in [11,13]:
    k1,k2=special_ks(n)
    print(n,'wrong c:',check(n,k1,Fr_(-1,4)),check(n,k2,Fr_(1)), ' right:',check(n,k1,Fr_(-1,8)),check(n,k2,Fr_(9,8)))
# perturb: drop one factor -> should fail
import blocks as B
orig=B.blocks_Fhat
def pert(n,k):
    a,b,c,d=orig(n,k); return a+[3],b,c,d
B.blocks_Fhat=pert
print('perturbed:',B.check(11,2,Fr_(-1,8)))
B.blocks_Fhat=orig
# cross-check V and exact ord for all k (L1) against exact phiadic for n=13
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import Fhat2, phiadic, Z
def ordF(n,k):
    a=normalize(*blocks_Fhat(n,k)); return sum(v for e,v in a[0].items() if e%n==0)
for n in [13,15]:
    f=Z.cyclotomic(n)
    print(n,[ordF(n,k) for k in range(n)],[phiadic(Fhat2(n,k),f)[0] for k in range(n)])
