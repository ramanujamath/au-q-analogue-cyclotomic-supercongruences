from vii_rowterm import *
from collections import Counter
def AP(s,st,L): return [s+st*j for j in range(L)]
def direct(n,k):
    num=[];den=[]
    num+=AP(1-2*k,2,n)*2+AP(1+2*k,2,n)*2+AP(1,2,n)*2
    den+=[2+4*n]+AP(2,2,2*n)+AP(2,2,n)*2+AP(2+2*k,2,n)
    num+=AP(1,2,k); den+=AP(1-2*k,2,k)+AP(2,2,k)+AP(2,2,n-k)
    num+=[2*n-2*k]; num+=[4*k+2]; den+=[2*k+1]; num+=[2*n]*3; num+=[4*n]; den+=[2*n]; num+=[4*n+2]; den+=[2*n+1]
    den+=[2*n-1-2*k]*2
    den+=[n]*2+AP(1,1,2*n-1); num+=AP(1,1,n-1)+AP(1,1,n)
    return num,den
for (kA,kB,name) in [(0,0,'k=0'),(Fq(1,2),Fq(1,2),'k=(n+1)/2'),(Fq(1,2),Fq(3,2),'k=(n+3)/2')]:
    Bl,mono=row_blocks(kA,kB)
    ok=True
    for n in [13,17,21]:
        k=int(kA*n+kB)
        num,den=direct(n,k)
        want=Counter()
        for e in num: want[e]+=1
        for e in den: want[e]-=1
        got=Counter()
        for (al,be,st,ga,de,mu) in Bl:
            L=int(ga*n+de); s0=int(al*n+be)
            for j in range(L): got[s0+st*j]+=mu
        w={e:v for e,v in want.items() if v}; g={e:v for e,v in got.items() if v}
        ok&= (w==g)
    print(name,'blocks match direct definition:',ok)
