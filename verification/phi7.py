from order3 import *
from math import comb
import sys
def transport(poly, flip):
    """poly in h at residue r; if flip, rewrite in h' where h = -1-h' (residue n-r)"""
    if not flip: return dict(poly)
    out={}
    for d,c in poly.items():
        for i in range(d+1):
            out[i]=out.get(i,F(0))+c*comb(d,i)*(-1)**d
    return out
def hpoly_from_y(a, dexp):
    """ y^a (1+y) (1-y)^dexp  as polynomial in h=y/(1-y), with 1/(1-y)=1+h, y=h/(1+h); return dict or None"""
    # y^a (1+y) (1-y)^dexp = h^a (1+h)^{-a} * (1+2h)/(1+h) * (1+h)^{-dexp}
    p=-a-1-dexp   # power of (1+h)
    if p<0: return None
    from collections import Counter
    res={}
    # h^a * (1+2h) * (1+h)^p
    for i in range(p+1):
        c=comb(p,i)
        for (j,cc) in ((0,1),(1,2)):
            res[a+i+j]=res.get(a+i+j,F(0))+c*cc
    return res
def phi7_check(n):
    global SPECIAL
    SPECIAL=[]
    N=(n+1)//2; m=N-1
    # top term third order residual
    V,rat,C,mono,P,const=ratio_logs(*blocks_Fhat(N,m),*blocks_R(n),n)
    pairpoly={r:{} for r in range(1,(n+1)//2)}
    total=const[3]
    for r in range(1,(n+1)//2):
        p=transport(P[3].get(r,{}),False); q2=transport(P[3].get(n-r,{}),True)
        for d,c in list(q2.items()): p[d]=p.get(d,F(0))+c
        pairpoly[r]=p
    # generic terms
    for k in range(m):
        V,rat,C,mono,_,_=ratio_logs(*blocks_Fhat(N,k),*blocks_R(n),n)
        if V!=3: return 'V'
        rho=(4*k+2)%n
        sums={r:C.get(r,0)+C.get(n-r,0) for r in range(1,(n+1)//2)}
        vals=list(sums.values()); base=max(set(vals),key=vals.count)
        assert base%2==0
        Cc=base//2
        val=rat*F(n)**Cc; E=mono
        dev={}
        for r in range(1,(n+1)//2):
            # (1-z^r)^{C_r}(1-z^{-r})^{C_{n-r}} = (1-z^r)^{C_r+C_{n-r}} (-z^{-r})^{C_{n-r}}
            s=sums[r]; val*=(-1)**abs(C.get(n-r,0)); E-= r*C.get(n-r,0)
            # (1-z^r)^{s} = (1-z^r)^{2Cc} (1-z^r)^{s-2Cc};  (1-z^r)^{2} = n-part: prod_{r<n/2}(1-z^r)(1-z^-r)=n, (1-z^r)^2=(1-z^r)(1-z^-r)(-z^r)
            val*=(-1)**abs(Cc); E+= r*Cc
            if s!=base: dev[r]=s-base
        # dev expected: -4 at pair of rho, +1 at pair of 2rho ; rewrite (1-z^r) for r=n-rho etc. in terms of y=z^rho
        yexp=0; dpow=0; plus=0
        for r,d in dev.items():
            if r==rho: pass
            elif r==n-rho: val*=(-1)**abs(d); yexp+= -d  # (1-z^{-rho}) = -z^{-rho}(1-z^rho) -> (1-z^r)^d with r=n-rho
            elif r==(2*rho)%n: pass
            elif r==n-(2*rho)%n: val*=(-1)**abs(d); E+= -d*(2*rho)   # (1-z^{-2rho}) = -z^{-2rho}(1-z^{2rho})
            else: return 'unexpected dev at %d'%r
        # now remaining: z^E * y^{yexp} * (1-y)^{d_rho} (1-y^2)^{d_2rho}, with d_rho=-4,d_2rho=+1
        merged = (3*rho)%n==0
        if merged:
            d1=dev.get(rho,dev.get(n-rho))
            if d1!=-3 or len(dev)!=1: return 'merged pattern %s'%dev
            # local factor here = (1-y)^{-3} times phases (y^{-1} absorbed via a); represent as y^a (1-y)^{-3}
            Etot=E+yexp*rho
            a=None
            for cand in (0,-1,1,2,-2,3,-3):
                if (cand*rho-Etot)%n==0: a=cand; break
            # poly in h: y^a (1+h)^3, y = h/(1+h); store as rational function numerator/denominator power handled by reduction later
            SPECIAL.append((rho, val, a))
            continue
        d1=dev.get(rho,dev.get(n-rho)); d2=dev.get((2*rho)%n,dev.get(n-(2*rho)%n))
        if (d1,d2)!=(-4,1): return 'dev pattern %s'%((d1,d2),)
        # (1-y^2) = (1-y)(1+y) -> y^a (1+y)(1-y)^{-3}
        # express z^E as y^a: need a with a*rho == E mod n, small |a|
        Etot=E+yexp*rho
        a=None
        for cand in (0,1,2,3,-1,-2,4,-3,5,6,-4,-5,-6):
            if (cand*rho-Etot)%n==0: a=cand; break
        if a is None: return 'zeta power not y-power'
        poly=hpoly_from_y(a,-3)
        if poly is None: return 'neg power a=%d'%a
        # place on pair representative
        if rho<(n+1)//2: rr=rho; flip=False
        else: rr=n-rho; flip=True
        tp=transport(poly,flip)
        for d,c in tp.items(): pairpoly[rr][d]=pairpoly[rr].get(d,F(0))+val*c
    # special merged pairs (3|n): h satisfies 3h^2+3h+1=0 ; reduce
    for (rho,val,a) in SPECIAL:
        rr = rho if rho<(n+1)//2 else n-rho
        flip = rho>=(n+1)//2
        # value poly of y^a (1+h)^3 in h (for residue rho): y = h/(1+h); y^a(1+h)^3 = h^a (1+h)^{3-a}
        def polymul(p,q_):
            o={}
            for i,c in p.items():
                for j,d in q_.items(): o[i+j]=o.get(i+j,F(0))+c*d
            return o
        def red(p):  # reduce Laurent poly in h modulo 3h^2+3h+1 to a + b h ; h^{-1} = -3h-3
            a0=F(0); b0=F(0)
            for d,c in p.items():
                # compute h^d as a+bh
                x=(F(1),F(0))
                base=(F(0),F(1)) if d>=0 else (F(-3),F(-3))
                for _ in range(abs(d)):
                    # (x0+x1 h)(b0'+b1' h) with h^2 = -h - 1/3
                    p0=x[0]*base[0]; p1=x[0]*base[1]+x[1]*base[0]; p2=x[1]*base[1]
                    x=(p0-p2/3, p1-p2)
                a0+=c*x[0]; b0+=c*x[1]
            return a0,b0
        poly={}
        hp={a:F(1)} if True else None
        onep={}
        e=3-a
        for i in range(e+1):
            from math import comb as cb
            onep[i]=F(cb(e,i)) if e>=0 else None
        if e<0: return 'merged negative'
        poly=polymul({a:F(1)},onep)
        poly={d:val*c for d,c in poly.items()}
        # transport if representative is n-rho: h_rho = -1 - h_rr ; easier: reduce in h_rho, and reduce pairpoly[rr] in h_rr then convert
        A,B=red(poly)          # in terms of h_rho
        P0,P1=red(pairpoly[rr]) # in terms of h_rr
        if flip:   # h_rho = -1 - h_rr
            A,B = A-B, -B
        if P1+B!=0: return 'merged pair irrational part %s'%(P1+B)
        total+= P0+A
        del pairpoly[rr]
    # check each pair polynomial constant
    for r,p in pairpoly.items():
        if any(c!=0 for d,c in p.items() if d>0): return 'pair %d not constant: %s'%(r,{d:c for d,c in p.items() if c})
        total+=p.get(0,F(0))
    return 'ok' if total==0 else 'total %s'%total
if __name__=='__main__':
    for n in [7,9,11,13,15,17,19,21,23,25,27]:
        print(n,phi7_check(n)); sys.stdout.flush()
