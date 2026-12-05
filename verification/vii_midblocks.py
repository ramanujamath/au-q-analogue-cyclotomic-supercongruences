from fractions import Fraction as F
from collections import defaultdict
def AP(s,st,L): return [s+st*j for j in range(L)]
def mid_blocks(n):
    """mid/R_B = sign * q^mono * prod(1-q^e)^{+-} * [Ptilde/(qD)] ; returns num,den,mono,sign"""
    m=(n-1)//2; k=m
    num=[];den=[];mono=0;sign=1
    # F(n,m)
    sign*=(-1)**n; mono+=n*n
    num+=AP(2-n,2,n)*2 + AP(n,2,n)*2 + AP(1,2,n)*2
    den+=[2+4*n] + AP(2,2,2*n) + AP(2,2,n)*2 + AP(n+1,2,n)
    num+=AP(1,2,k); den+=AP(2-n,2,k) + AP(2,2,k) + AP(2,2,n-k)
    # -R(n,m): -( -B(X-B)(1+qB)(1-X)^3(1+X)(1+qX)/(q (X/q-B)^2 D) )
    #  = B(X-B)... ; B=q^{n-1}; X-B = -q^{n-1}(1-q^{n+1})
    mono+=(n-1); sign*=-1; mono+=(n-1); num+=[n+1]
    num+=[2*n]; den+=[n]          # 1+q^n
    num+=[2*n]*3                  # (1-X)^3
    num+=[4*n]; den+=[2*n]        # 1+X
    num+=[4*n+2]; den+=[2*n+1]    # 1+qX
    mono+=-1                      # 1/q
    mono+=-(2*n-2); den+=[n]*2    # (X/q-B)^2
    mono+=1                       # 1/D = q/(qD)
    # / R_B = q^{(1-n)/2}(1-q^n)^2 [2n-1,n-1] /(1+q^{n^2})
    mono-= (1-n)//2
    den+=[n]*2
    den+=AP(1,1,2*n-1); num+=AP(1,1,n-1)+AP(1,1,n)
    num+=[2*n*n]; den+=[n*n]      # divide by (1+q^{n^2}) -> multiply (1-q^{n^2})/(1-q^{2n^2})
    return num,den,mono,sign
if __name__=='__main__':
    for n in [13,17,19,21]:
        num,den,mono,sign=mid_blocks(n)
        C=defaultdict(int); V=0
        for e,s in [(e,1) for e in num]+[(e,-1) for e in den]:
            e=abs(e)
            if e%n==0: V+=s
            else: C[e%n]+=s
        m=(n-1)//2
        sums={r:C[r]+C[n-r] for r in range(1,m+1)}
        vals=list(sums.values()); base=max(set(vals),key=vals.count)
        dev={r:v-base for r,v in sums.items() if v!=base}
        print('n=',n,'V(blocks)=',V,' base pair-mult=',base,' deviations:',dev)
