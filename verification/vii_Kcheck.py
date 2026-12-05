from vii_rowterm import *
def lead(expr_x, order_hint=3):
    s=sp.series(expr_x,xx,0,order_hint).removeO()
    for j in range(order_hint):
        cj=sp.simplify(s.coeff(xx,j))
        if cj!=0: return j,sp.factor(cj)
    return None
def PtD(kA,kB):
    y=1+xx; qv=zz*(1+xx)**(1/NN)
    Bv = 1 if (kA==0 and kB==0) else qv**int(2*kB-1)*y if kA==Fq(1,2) else None
    if kA==Fq(1,2): Bv=qv**int(2*kB)*y/qv   # q^{2k} = q^{n+2kB} = y q^{2kB}... with 2k = n + 2kB? k=(n+1)/2 -> 2k=n+1 -> B=y q
    if kA==Fq(1,2): Bv=y*qv**int(2*kB-1+1-1)
    X=y**2
    if kA==0: Bv=qv**int(2*kB)
    else: Bv=y*qv**int(2*kB)        # 2k = n + 2kB  => B = q^n q^{2kB} = y q^{2kB}
    C=1/Bv
    Pt=1 - qv*X**2*(qv+Bv+C+2) + qv*X**3*(2*qv+qv*Bv+qv*C+1) - qv**3*X**5
    D=-qv*Bv**2*X**2+qv**2*Bv*X**4+qv*Bv*X**3-2*qv*Bv*X**2+qv*Bv*X+Bv-qv*X**2
    return lead(Pt),lead(D)
def Kcheck(c,kA,kB):
    Bl,monoF=row_blocks(kA,kB)
    n=8*t+c; m=4*t+sp.Rational(c-1,2)
    pieces,mults,mono,signexp=analyse(c,Bl,0)
    mono+= monoF(n)
    mults=list(mults)+[(2*n,1),(n,-1)]
    segs=segments(c,pieces)
    E=mono; sexp=signexp; dev={}; Cts=[]
    for (rho,first,last,members) in segs:
        cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
        Ct=sum(p[3] for p in members)
        for p in members:
            if p[4]:
                sexp+= p[3]*cnt; E+= -p[3]*sp.summation(rr,(i_,0,cnt-1))
        Cts.append((rho,first,last,Ct))
    vals=[ct for (_,f,l,ct) in Cts if not (f.A==0 and l.A==0) and not (f.A==l.A and f.A!=0 and (l-f).A==0)]
    base=max(set(vals),key=vals.count) if vals else 0
    loc=[(rho,f,l,ct-base) for (rho,f,l,ct) in Cts if ct!=base]
    C=sp.Rational(base,2)
    val=sp.Integer(1)
    for s,mu in mults: val*=(-s)**mu
    V=sum(mu for s,mu in mults)
    E+= C*m*(m+1)/2; sexp+= C*m
    # local deviation factors
    locfac=sp.Integer(1)
    for (rho,f,l,d) in loc:
        assert (l-f).A==0, ('long deviation',rho,f,l,d)
        L0=f; 
        for j in range(int((l-f).B)//4+1):
            rpos=f+4*j
            # zeta^{r} with r = A t + B ; A t = (A/8)(n-c)
            if rpos.A==0: zr=zz**int(rpos.B)
            else:
                # r = (A/8)(n - c) + B ; with A=4 -> (n-c)/2 + B = (n+1)/2 + (B - (c+1)/2) -> w * z^{B-(c+1)/2}
                assert rpos.A==4
                zr=ww*zz**sp.Integer(rpos.B-sp.Rational(c+1,2))
            locfac*= (1-zr)**d
    Ee=sp.expand(E.subs(t,(NN-c)/8)); se=sp.expand(sexp.subs(t,(NN-c)/8))
    (jp,Pl),(jd,Dl)=PtD(kA,kB)
    return dict(V_blocks=V, ordP=jp, ordD=jd, val=val.subs(t,(NN-c)/8), sign_exp=se, E=Ee, locfac=locfac, Plead=Pl, Dlead=Dl, base=base)
if __name__=='__main__':
    for (kA,kB,name) in [(0,0,'k=0'),(Fq(1,2),Fq(1,2),'k=m+1'),(Fq(1,2),Fq(3,2),'k=m+2')]:
        for c in [1,3,5,7]:
            print(name,'c=',c,Kcheck(c,kA,kB))
