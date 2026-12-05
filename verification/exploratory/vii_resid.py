from vii_midcheck import *
def residuals(c):
    n=8*t+c
    pieces,mults,mono,signexp=analyse(c,mid_sym_blocks(),0)
    segs=segments(c,pieces)
    out=[]
    for (rho,first,last,members) in segs:
        Ct=sum(p[3] for p in members)
        tot={1:{},2:{}}
        for p in members:
            pe=poly_of_element(p,n)
            for o in (1,2):
                for d,v in pe[o].items(): tot[o][d]=tot[o].get(d,0)+v
        res={(o,d):sp.factor(sp.simplify(v)) for o in (1,2) for d,v in tot[o].items() if d>0 and sp.simplify(v)!=0}
        out.append((rho,str(first),str(last),Ct,res))
    return out
for c in [1,3]:
    print('c=',c)
    for row in residuals(c): print('  ',row)
