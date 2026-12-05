import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
for n in [11,13,17]:
    f=Z.cyclotomic(n); m=(n-1)//2
    out=[]
    for k in range(m):
        s=Fhat2(n,k)+Fhat2(n,n-1-k)
        out.append(phiadic(s,f)[0] if s.n!=0 else 'inf')
    print('n=',n,' ord(F(k)+F(n-1-k)) for k<m:',out, ' middle:',phiadic(Fhat2(n,m),f)[0])
    sys.stdout.flush()
