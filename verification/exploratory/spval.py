import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
for n in [7,11,13,17,19,23,29]:
    m=(n-1)//2; f=Z.cyclotomic(n); Qf=Q(f)
    ords=[phiadic(Fhat2(n,k),f)[0] for k in range(n)] if n<24 else None
    # special indices: 2n-4k-3 = ±n or 2n-4k-1 = ±n
    sp=[k for k in range(n) if (2*n-4*k-3) in (n,-n) or (2*n-4*k-1) in (n,-n)]
    eps=(-1)**m
    R=Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    vals=[]
    for k in sp:
        t=Fhat2(n,k)*mono(-4)
        ratio=Fr(t.n*R.d,t.d*R.n)
        v,u=phiadic(ratio,f); r=modf(u,f,1)
        vals.append((k,v,r if r.degree()<=0 else 'nonconst'))
    print('n=',n,'n mod 4=',n%4,' special',vals, ' (ords check)',[ords[k] for k in sp] if ords else ''); sys.stdout.flush()
