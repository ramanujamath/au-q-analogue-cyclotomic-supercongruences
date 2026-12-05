from xvii_trunc import *
import itertools
for n in [5,7,11,13]:
    f=Z.cyclotomic(n); s=S(n,term17); v,u=phiadic(s,f); r=modf(u,f,1)
    found=[]
    # try r == c * q^j / prod (1+q^a)^e  i.e. r*prod ≡ c q^j
    cands=[(a,e) for a in range(1,n) for e in (1,2,3)]
    for extra in [[]]+[[c] for c in cands]:
        mult=Q(Z([1]))
        for a,e in extra: mult*=Q((1+q**a)**e)
        rr=(r*mult)%Q(f)
        for j in range(n):
            t=(rr*Q(q**(n-j)))%Q(f)  # rr / q^j
            if t.degree()<=0:
                found.append((extra,j,t)); break
        if found: break
    print(n, found[:1])
