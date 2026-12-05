import sympy as sp
from fractions import Fraction as F
t,r,h=sp.symbols('t r h')
ORD=4
def top_blocks():
    # (alpha, beta, step, gamma(num,den of n coefficient), delta, mult)  exponent start = alpha*n+beta, length = gamma*n+delta
    B=[]
    B.append((4,0,1,0,1,+1))                 # 8k+4 = 4n
    B.append((0,4,4,1,1,+1))                 # (q^4;q^4)_{n+1}
    B.append((0,1,2,F(1,2),F(1,2),+4))       # (q;q^2)_N ^4
    B.append((-2,3,2,F(1,2),F(1,2),+2))      # (q^{3-2n};q^2)_N ^2
    B.append((2,-1,2,F(1,2),F(1,2),+2))      # (q^{2n-1};q^2)_N ^2
    B.append((-1,0,1,0,1,-2))                # (1-q^{-n})^2 den
    B.append((-1,2,1,0,1,-2))                # (1-q^{2-n})^2 den
    B.append((0,2,2,1,1,-2))                 # (q^2;q^2)_{n+1}^2 den
    B.append((0,4,4,F(1,2),F(1,2),-2))       # (q^4;q^4)_N^2 den
    B.append((0,4,4,1,0,-2))                 # (q^4;q^4)_n^2 den
    B.append((0,4,4,0,1,-2))                 # (q^4;q^4)_1^2 den
    B.append((2,2,1,0,1,+4))                 # (1-q^{2n+2})^4
    B.append((4,4,1,0,1,-1))                 # (1-q^{4n+4})
    B.append((2,0,1,0,1,+1))                 # 1-q^{2n}  (4N-2)
    B.append((0,4,1,0,1,+2))                 # (1-q^4)^2
    # R inverse: R = eps q^{1-n} (1-q^n)^4/(1-q^{2n})
    B.append((1,0,1,0,1,-4))
    B.append((2,0,1,0,1,+1))
    return B
def top_mono(n):
    N=(n+1)//2; k=N-1
    return (2*N*N-4*k)+(4*k*k-4*k)-4-(1-n)
# numeric validation of block list vs blocks.py
if __name__=='__main__':
    from blocks import blocks_Fhat, blocks_R
    from collections import Counter
    for n in [11,13,15]:
        N=(n+1)//2;k=N-1
        a=blocks_Fhat(N,k); b=blocks_R(n)
        want=Counter(); 
        for e in a[0]: want[e]+=1
        for e in a[1]: want[e]-=1
        for e in b[0]: want[e]-=1
        for e in b[1]: want[e]+=1
        got=Counter()
        for (al,be,st,ga,de,mu) in top_blocks():
            L=int(ga*n+de); s0=al*n+be
            for j in range(L): got[s0+st*j]+=mu
        diff={e:v for e,v in (want-got).items() if v}; diff2={e:v for e,v in (got-want).items() if v}
        want={e:v for e,v in want.items() if v}; got={e:v for e,v in got.items() if v}
        print(n,'blocks match:',want==got, 'mono',a[2]-b[2],top_mono(n))
