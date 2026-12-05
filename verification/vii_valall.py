from vii_rowterm_check import direct
bad=[]
for n in range(7,202,2):
    m=(n-1)//2
    for k in range(n):
        num,den=direct(n,k)
        v=sum(1 for e in num if e%n==0)-sum(1 for e in den if e%n==0)
        v+= 1 - 1   # (1+q^{n^2}) factor: (1-q^{2n^2})/(1-q^{n^2}) -> 0
        vp=1 if k in (m,m+1) else 0
        vd=1 if k in (m,m+1) else 0
        tot=v+vp-vd
        need=0 if k==m else 2
        if tot!=need: bad.append((n,k,tot)); break
print('valuation lemma failures (relative to R_B) for odd n<=201:',bad[:5],len(bad))
