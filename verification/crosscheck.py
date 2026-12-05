from symbeng import *
from blocks import blocks_Fhat, blocks_R
from collections import defaultdict
def direct_profile(n):
    N=(n+1)//2;k=N-1
    a=blocks_Fhat(N,k); b=blocks_R(n)
    C=defaultdict(int)
    for e,s in [(e,1) for e in a[0]]+[(e,-1) for e in a[1]]+[(e,-1) for e in b[0]]+[(e,1) for e in b[1]]:
        e=abs(e)
        if e%n: C[e%n]+=s
    return C
for c in [1,3,5,7]:
    for tv in [2,3,6]:
        n=8*tv+c; m=(n-1)//2
        pieces,mults,mono,se=analyse(c,top_blocks(),0)
        # symbolic per-r' raw (unmirrored-own and mirrored) counts at this t
        own=defaultdict(int)
        for (lo,hi,b,mu,mir,s) in pieces:
            L=int(lo.expr().subs(t,tv)); H=int(hi.expr().subs(t,tv))
            for rr in range(L,H+1,b):
                own[(rr,mir)]+=mu
        D=direct_profile(n)
        ok=all(own[(rr,False)]==D.get(rr,0) and own[(rr,True)]==D.get(n-rr,0) for rr in range(1,m+1))
        extra=[k for k in own if not(1<=k[0]<=m)]
        print('n=',n,'segmentation matches direct residue counts:',ok,' out-of-range entries:',extra[:3])
