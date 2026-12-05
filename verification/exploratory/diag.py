import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
    from xvii_trunc import S, term17
for N in [11,13]:
    f=Z.cyclotomic(N)
    A=Fr(Z([0])); B=Fr(Z([0]))
    oa=[];ob=[]
    for k in range(N+1):
        t=Fhat2(N-k,k); A=A+t; oa.append(phiadic(t,f)[0] if t.n!=0 else '-')
    for j in range(N):
        t=Ghat2(j,N-j); B=B+t; ob.append(phiadic(t,f)[0] if t.n!=0 else '-')
    D=(A-B)*mono(-4)-S(N,term17)
    print('N=',N,'identity holds:',D.n==0)
    print('  ord F(N-k,k):',oa)
    print('  ord G(j,N-j):',ob)
