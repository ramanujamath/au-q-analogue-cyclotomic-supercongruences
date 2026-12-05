import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from fit import *
def gbin(N,K): return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
for n in [3,9,15,19,21,23,25,27]:
    e=(n-1)//2
    D=S(n,term7)-Fr((1-q**n)**2*gbin(2*n-1,n-1), q**e*(1+q**(n*n)))
    out=[f'Phi_{d}^{phiadic(D,Z.cyclotomic(d))[0]}' for d in range(2,n+1) if n%d==0]
    print('VII',n,', '.join(out)); sys.stdout.flush()
