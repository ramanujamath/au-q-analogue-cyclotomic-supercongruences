import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from vii_row import *
for n in [11,13,17]:
    f=Z.cyclotomic(n)
    for N in [n,(n+1)//2]:
        vs=[]
        for k in range(N):
            t_=Rvii(N,k)*Fvii(N,k)
            vs.append(phiadic(t_,f)[0] if t_.n!=0 else 'inf')
        print('n=',n,'N=',N,vs); sys.stdout.flush()
