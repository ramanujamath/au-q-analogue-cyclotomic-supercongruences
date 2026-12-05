import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()):
    from row17b import *
for n in [7,11,13,17,19]:
    f=Z.cyclotomic(n); m=(n-1)//2; eps=(-1)**m
    terms=[Fhat2(n,k)*mono(-4) for k in range(n)]
    ords=[phiadic(t,f)[0] for t in terms]
    special=[k for k in range(n) if ords[k]==3]; mid=[m]
    gen=[k for k in range(n) if k not in special and k!=m]
    Sp=Fr(Z([0])); Gn=Fr(Z([0]))
    for k in special: Sp=Sp+terms[k]
    for k in gen: Gn=Gn+terms[k]
    Md=terms[m]
    RHS=Fr(Z([eps])*q*(1-q**n)**3, q**n*(1+q**n))
    o=lambda x: phiadic(x,f)[0] if x.n!=0 else 'inf'
    print(f'n={n} special k={special}: ord(Sp)={o(Sp)}, ord(Sp-RHS)={o(Sp-RHS)}, ord(Gen)={o(Gn)}, ord(Mid)={o(Md)}, ord(Gen+Mid)={o(Gn+Md)}, ord(Sp+Mid-RHS)={o(Sp+Md-RHS)}')
    sys.stdout.flush()
