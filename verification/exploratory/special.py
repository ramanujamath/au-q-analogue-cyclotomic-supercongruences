import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
from collections import Counter
def cyclo_exps(P, maxd):
    e={}
    for d in range(1,maxd+1):
        f=Z.cyclotomic(d); c=0
        while True:
            qq,r=divmod(P,f)
            if r!=0: break
            P=qq; c+=1
        if c: e[d]=c
    return e,P
def to_blocks(e, maxd):
    # write prod Phi_d^{e_d} = prod_j (1-q^j)^{c_j} (up to sign): c_j = sum_{d|j} mu(j/d) e_d ... solve via Mobius: e_d = sum_{j: d|j} c_j
    c={}
    for j in range(maxd,0,-1):
        s=e.get(j,0)-sum(c.get(k,0) for k in range(2*j,maxd+1,j))
        if s: c[j]=s
    return c
for n in [11,13]:
    m=(n-1)//2; f=Z.cyclotomic(n)
    ords=[phiadic(Fhat2(n,k),f)[0] for k in range(n)]
    sp=[k for k in range(n) if ords[k]==3]
    eps=(-1)**m
    R=Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    for k in sp:
        t=Fhat2(n,k)*mono(-4)
        ratio=Fr(t.n*R.d, t.d*R.n)
        D=max(ratio.n.degree(),ratio.d.degree())+1
        en,un=cyclo_exps(ratio.n,D); ed,ud=cyclo_exps(ratio.d,D)
        e=Counter(en); e.subtract(Counter(ed)); e={d:v for d,v in e.items() if v}
        cb=to_blocks(e,D)
        print(f'n={n} k={k}: leftover units num={un} den={ud}')
        print('   (1-q^j)^c blocks:', dict(sorted(cb.items())))
    sys.stdout.flush()
