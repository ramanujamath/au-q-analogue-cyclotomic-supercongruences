import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
    from xvii_trunc import S
for N in range(1,8):
    row=Fr(Z([0]))
    for k in range(N): row=row+Fhat2(N,k)
    d=S(N,term17)-row*mono(-4)
    print('N=',N,'row identity', 'OK' if d.n==0 else 'FAIL')
# valuations along the row
for n in [11,13]:
    f=Z.cyclotomic(n)
    vs=[phiadic(Fhat2(n,k),f)[0] for k in range(n)]
    print('n=',n,'ord_Phi_n F(n,k), k=0..n-1:',vs)
