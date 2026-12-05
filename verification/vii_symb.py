from fractions import Fraction as Fq
def mid_sym_blocks():
    h=Fq(1,2)
    B=[]
    B+= [(-1,2,2,h,-h,+2),(0,1,2,h,h,+2)]      # (q^{2-n};q^2)_n^2 split
    B+= [(1,0,2,1,0,+2),(0,1,2,1,0,+2)]
    B+= [(4,2,1,0,1,-1),(0,2,2,2,0,-1),(0,2,2,1,0,-2),(1,1,2,1,0,-1)]
    B+= [(0,1,2,h,-h,+1),(-1,2,2,h,-h,-1),(0,2,2,h,-h,-1),(0,2,2,h,h,-1)]
    B+= [(1,1,1,0,1,+1),(2,0,1,0,1,+1),(1,0,1,0,1,-1),(2,0,1,0,1,+3),(4,0,1,0,1,+1),(2,0,1,0,1,-1),(4,2,1,0,1,+1),(2,1,1,0,1,-1),(1,0,1,0,1,-2)]
    B+= [(1,0,1,0,1,-2),(0,1,1,2,-1,-1),(0,1,1,1,-1,+1),(0,1,1,1,0,+1)]
    return B
if __name__=='__main__':
    from vii_midblocks import mid_blocks
    from collections import Counter
    for n in [13,15,17]:
        num,den,mono,sign=mid_blocks(n)
        want=Counter()
        for e in num:
            if e not in (2*n*n,): want[e]+=1
        for e in den:
            if e not in (n*n,): want[e]-=1
        got=Counter()
        for (al,be,st,ga,de,mu) in mid_sym_blocks():
            L=int(ga*n+de); s0=al*n+be
            for j in range(L): got[s0+st*j]+=mu
        w={e:v for e,v in want.items() if v}; g={e:v for e,v in got.items() if v}
        print(n,'symbolic blocks match:',w==g,' mono',mono, n*n+(n-1)//2)
