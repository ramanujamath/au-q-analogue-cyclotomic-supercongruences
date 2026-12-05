import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
for n in [7,9,11,13,15,17,19,21]:
    f=Z.cyclotomic(n); N=(n+1)//2; m=N-1; eps=(-1)**m
    R=Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    top=Fhat2(N,m)*mono(-4)
    gen=Fr(Z([0]))
    for k in range(m): gen=gen+Fhat2(N,k)
    gen=gen*mono(-4)
    o=lambda X: phiadic(X,f)[0] if X.n!=0 else 'inf'
    print('n=',n,' ord(top-R)=',o(top-R),' ord(gen)=',o(gen),' ord(top+gen-R)=',o(top+gen-R)); sys.stdout.flush()
