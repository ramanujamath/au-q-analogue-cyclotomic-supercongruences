import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from vii_row import *
def gbin(N,K): return qpoch(1,1,N)//(qpoch(1,1,K)*qpoch(1,1,N-K))
for n in [7,9,11,13,15]:
    f=Z.cyclotomic(n); m=(n-1)//2; e=(n-1)//2
    RB=Fr((1-q**n)**2*gbin(2*n-1,n-1), q**e*(1+q**(n*n)))
    mid=Fr(Z([-1]))*Rvii(n,m)*Fvii(n,m)
    gen=Fr(Z([0]))
    for k in range(n):
        if k!=m: gen=gen+Fr(Z([-1]))*Rvii(n,k)*Fvii(n,k)
    o=lambda X_: phiadic(X_,f)[0] if X_.n!=0 else 'inf'
    print('n=',n,' ord(mid-RB)=',o(mid-RB),' ord(gen)=',o(gen),' ord(mid+gen-RB)=',o(mid+gen-RB)); sys.stdout.flush()
