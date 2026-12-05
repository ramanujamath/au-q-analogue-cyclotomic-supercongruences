import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from xvii_trunc import *
def ident(r,n,f,maxb=4):
    for b in range(0,maxb+1):
      for e in range(-4,5):
        for g in range(-2,3):  # factor (1+q^2)^g
          mult=Q(Z([1]))
          num=(1-q)**b
          fac=Q(num)
          if e>=0: fac*=Q((1+q)**e)
          if g>=0: fac*=Q((1+q*q)**g)
          den=Z([1])
          if e<0: den*=(1+q)**(-e)
          if g<0: den*=(1+q*q)**(-g)
          # r*den / fac  == c q^j ?
          dd=Q(fac); 
          gg,s,t=dd.xgcd(Q(f)); inv=s/gg[0]
          rr=(r*Q(den)*inv)%Q(f)
          for j in range(n):
            t=(rr*Q(q**((n-j)%n)))%Q(f)
            if t.degree()<=0: return dict(b=b,e=e,g=g,j=j,c=t[0] if t.degree()==0 else 0)
    return None
for n in [5,7,11,13,17]:
    f=Z.cyclotomic(n); s=S(n,term17); v,u=phiadic(s,f); r=modf(u,f,1)
    print(n,'(-1/n)=',(-1)**((n-1)//2), ident(r,n,f))
