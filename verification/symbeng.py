import sympy as sp
from fractions import Fraction as F
from math import floor, ceil
from symb import top_blocks
t,r,h,i_=sp.symbols('t r h i')
class Aff:
    def __init__(s,A,B): s.A=sp.Rational(A); s.B=sp.Rational(B)
    def __add__(s,o): o=o if isinstance(o,Aff) else Aff(0,o); return Aff(s.A+o.A,s.B+o.B)
    def __sub__(s,o): o=o if isinstance(o,Aff) else Aff(0,o); return Aff(s.A-o.A,s.B-o.B)
    def __rsub__(s,o): return Aff(0,o)-s
    def mul(s,k): return Aff(s.A*k,s.B*k)
    def key(s): return (s.A,s.B)
    def expr(s): return s.A*t+s.B
    def __repr__(s): return f'{s.A}t+{s.B}'
def amax(a,b): return a if a.key()>=b.key() else b
def amin(a,b): return a if a.key()<=b.key() else b
def lt(a,b): return a.key()<b.key()
def series_coeffs_nonmult(lam):
    u1=lam; u2=lam*(lam-1)/2; u3=lam*(lam-1)*(lam-2)/6
    return {1:{1:-u1}, 2:{1:-u2, 2:-u1**2/2}, 3:{1:-u3, 2:-u1*u2, 3:-u1**3/3}}
def mult_coeffs(s):
    c=[sp.expand_func(sp.binomial(s,j+1))/s for j in range(4)]
    return {1:c[1], 2:c[2]-c[1]**2/2, 3:c[3]-c[1]*c[2]+c[1]**3/3}
def analyse(c, blocks, mono_fn, extra_pieces=None, ORDS=(1,2,3)):
    n=8*t+c; nA=Aff(8,c); m=Aff(4,(c-1)//2)
    pieces=[]   # (lo,hi (Aff, inclusive, in r' coords), step, mu, mirrored, s)
    mults=[]    # (s, mu)
    mono=sp.Integer(0); signexp=sp.Integer(0)
    for (al,be,b,ga,de,mu) in blocks:
        S=Aff(8*al, al*c+be); L=Aff(8*ga, ga*c+de)
        if al<0:
            # negative block: exps S+b j <0 ; convert
            last=S+(L-1).mul(b)
            Snew=Aff(0,0)-last
            # monomial += mu*sum_j (S + b j) = mu*(L*S + b L(L-1)/2)
            Le=L.expr(); Se=S.expr()
            mono+= mu*(Le*Se + b*Le*(Le-1)/2)
            signexp+= mu*Le
            S=Snew
        Se=S.expr(); Le=L.expr()
        # windows
        tbig=10**6
        Sv=float(S.A*tbig+S.B); Ev=float((S+(L-1).mul(b)).A*tbig+(S+(L-1).mul(b)).B); nv=8*tbig+c
        s_lo=int(Sv//nv); s_hi=int(Ev//nv)
        for s in range(s_lo,s_hi+1):
            # j_lo = ceil((s n - S)/b) ; (s n - S) = Aff(8s - S.A, s c - S.B)
            D=Aff(8*s,s*c)-S
            assert (D.A/b).is_integer
            jlo=Aff(D.A/b, sp.ceiling(D.B/b))
            D2=Aff(8*(s+1),(s+1)*c)-S
            jhi=Aff(D2.A/b, sp.ceiling(D2.B/b)-1)
            jlo=amax(jlo,Aff(0,0)); jhi=amin(jhi,L-1)
            cnt=jhi-jlo+1
            if cnt.A<0 or (cnt.A==0 and cnt.B<=0): continue
            rlo=S+jlo.mul(b)-Aff(8*s,s*c); rhi=S+jhi.mul(b)-Aff(8*s,s*c)
            if rlo.key()==(0,0):
                mults.append((s,mu)); rlo=rlo+b
                if lt(rhi,rlo): continue
            # split at mid: r<=m stays, r>=m+1 mirrored
            if not lt(m,rlo):   # rlo <= m
                hi1=amin(rhi, m - ((m-rlo).B % b if False else 0))
                # largest r in AP <= m : rlo + b*floor((m-rlo)/b); (m-rlo).A divisible by b?
                d=m-rlo; assert (d.A/b).is_integer
                top=rlo+Aff(d.A, sp.floor(d.B/b)*b)  # rlo + b*floor(d/b)
                hi1=amin(rhi,top)
                pieces.append((rlo,hi1,b,mu,False,s))
                nxt=hi1+b
            else:
                nxt=rlo
            if not lt(rhi,nxt):
                # mirrored: r'=n-r  -> lo'=n-rhi, hi'=n-nxt
                pieces.append((nA-rhi, nA-nxt, b, mu, True, s))
    mono+= mono_fn
    return pieces, mults, mono, signexp

def poly_of_element(piece, nexpr):
    lo,hi,b,mu,mir,s=piece
    if not mir:
        lam=(r+s*nexpr)/nexpr
        co=series_coeffs_nonmult(lam)
        return {o:{d:mu*sp.expand(v) for d,v in co[o].items()} for o in co}
    lam=(nexpr-r+s*nexpr)/nexpr
    co=series_coeffs_nonmult(lam)
    out={}
    for o,pol in co.items():
        acc={}
        for d,v in pol.items():
            # h_orig^d = (-1-h)^d
            ex=sp.expand((-1-h)**d)
            for dd in range(d+1):
                cf=ex.coeff(h,dd)
                if cf!=0: acc[dd]=acc.get(dd,0)+mu*v*cf
        out[o]={d:sp.expand(v) for d,v in acc.items()}
    return out
def segments(c,pieces):
    m=Aff(4,(c-1)//2)
    segs=[]
    for rho in range(4):
        cov=[p for p in pieces if (p[0].B-rho)%p[2]==0]
        pts={(1,):None}
        bps=[Aff(0,1),m+1]+[p[0] for p in cov]+[p[1]+1 for p in cov]
        uniq={}
        for x in bps: uniq[x.key()]=x
        bps=sorted(uniq.values(),key=lambda a:a.key())
        for a,b_ in zip(bps,bps[1:]):
            if lt(a,Aff(0,1)) or lt(m,a): continue
            first=a+((rho-a.B)%4)
            last=(b_-1)-(((b_-1).B-rho)%4)
            if lt(last,first): continue
            cntA=(last-first)
            members=[p for p in cov if not lt(first,p[0]) and not lt(p[1],last)]
            segs.append((rho,first,last,members))
    return segs
def check_top(c, ORDS=(1,2)):
    n=8*t+c; m=4*t+sp.Rational(c-1,2)
    pieces,mults,mono,signexp=analyse(c,top_blocks(),0)
    N=(n+1)/2; k=N-1
    mono+= (2*N*N-4*k)+(4*k*k-4*k)-4-(1-n)
    signexp+= m   # epsilon of R
    segs=segments(c,pieces)
    # coverage sanity: total count of r' covered per class must equal number of r'≡rho in [1,m]
    Ctots=set(); consts={o:sp.Integer(0) for o in ORDS}; E=mono; sexp=signexp
    for (rho,first,last,members) in segs:
        Ct=sum(p[3] for p in members); Ctots.add(Ct)
        cnt=(last.expr()-first.expr())/4+1
        rr=first.expr()+4*i_
        for p in members:
            if p[4]:
                sexp+= p[3]*cnt
                E+= -p[3]*sp.summation(rr,(i_,0,cnt-1))
        tot={o:{} for o in ORDS}
        for p in members:
            pe=poly_of_element(p,n)
            for o in ORDS:
                for d,v in pe[o].items(): tot[o][d]=tot[o].get(d,0)+v
        for o in ORDS:
            for d,v in tot[o].items():
                v=sp.simplify(v)
                if d>0 and v!=0: return f'order {o} h^{d} nonzero on segment rho={rho} [{first},{last}]: {sp.factor(v)}'
                if d==0:
                    consts[o]+= sp.summation(v.subs(r,rr),(i_,0,cnt-1))
    if len(Ctots)!=1: return f'multiplicity not constant: {Ctots}'
    twoC=Ctots.pop()
    # multiples and monomial
    val=sp.Integer(1)
    for s,mu in mults:
        val*= sp.Integer(-s)**mu
        mc=mult_coeffs(s)
        for o in ORDS: consts[o]+= mu*mc[o]
    for o in ORDS:
        consts[o]+= (mono/n)*sp.Rational((-1)**(o+1),o)
    res={o:sp.simplify(consts[o]) for o in ORDS}
    C=sp.Rational(twoC,2)
    E+= C*m*(m+1)/2
    sexp+= C*m
    return dict(twoC=twoC, val=val, E_over_n=sp.factor(sp.simplify(E/n)), signexp=sp.expand(sexp), consts=res)
