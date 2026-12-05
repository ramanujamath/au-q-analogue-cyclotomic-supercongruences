from flint import fmpz_poly as Z, fmpq_poly as Q, fmpq
from functools import lru_cache
q=Z([0,1])
def qpoch(a_exp, step, n, sign=1):
    # prod_{j<n} (1 - sign*q^{a_exp+step*j})
    r=Z([1])
    for j in range(n):
        e=a_exp+step*j; r*= Z([1])-sign*q**e
    return r
def cyclo(n):
    return Z.cyclotomic(n) if hasattr(Z,'cyclotomic') else None
def qint(n): return sum((q**i for i in range(n)),Z([0]))
class Fr:
    def __init__(s,n,d=Z([1])):
        g=n.gcd(d); s.n=n//g; s.d=d//g
    def __add__(s,o):
        return Fr(s.n*o.d+o.n*s.d, s.d*o.d)
    def __sub__(s,o): return Fr(s.n*o.d-o.n*s.d, s.d*o.d)
    def __mul__(s,o): return Fr(s.n*o.n,s.d*o.d)
def val(p,f):
    v=0
    while True:
        qq,r=divmod(p,f)
        if r!=0: return v,p
        p=qq; v+=1
def phiadic(F, f):
    """return (v, unit) with F = f^v * unit, unit as Fr"""
    vn,un=val(F.n,f); vd,ud=val(F.d,f)
    return vn-vd, Fr(un,ud)
def modf(F,f,r=1):
    """reduce Fr with denominator coprime to f modulo f^r -> fmpq_poly"""
    m=f**r
    # inverse of d mod m via xgcd over Q
    d=Q(F.d); mm=Q(m)
    g,s,t=d.xgcd(mm)
    assert g.degree()==0
    inv=s/g[0]
    return (Q(F.n)*inv) % mm
