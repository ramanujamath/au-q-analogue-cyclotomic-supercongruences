import os
from symbeng import *
from symb import top_blocks
import sympy as sp
c=1
n=8*t+c; m=4*t
desc=['1-q^{4n}','(q^4;q^4)_{n+1}','(q;q^2)_N','(q^{3-2n};q^2)_N','(q^{2n-1};q^2)_N','1-q^{-n}','1-q^{2-n}','(q^2;q^2)_{n+1}',
      '(q^4;q^4)_N','(q^4;q^4)_n','(q^4;q^4)_1','1-q^{2n+2}','1-q^{4n+4}','1-q^{2n}','1-q^4','1-q^{n}','1-q^{2n}']
B=top_blocks()
rows=[]; allp=[]; mults_all=[]; mono_total=sp.Integer(0); sexp_total=sp.Integer(0)
for bi,blk in enumerate(B):
    pcs,mu_,mo,se=analyse(c,[blk],0)
    mono_total+=mo; sexp_total+=se
    for (s,mu) in mu_: mults_all.append((bi,s,mu))
    for p in pcs:
        allp.append((bi,p))
def aff(a): 
    A,Bv=a.A,a.B
    if A==0: return f'{Bv}'
    s=f'{A}t' if A!=1 else 't'
    return s+(f'+{Bv}' if Bv>0 else (f'{Bv}' if Bv<0 else ''))
lines=[]
lines.append(r'\begin{longtable}{@{}rllllrl@{}}')
lines.append(r'\toprule \# & block & $s$ & folded range of $r$ & step & $\mu$ & mirrored\\\midrule')
for idx,(bi,p) in enumerate(allp):
    lo,hi,b,mu,mir,s=p
    lines.append(f'{idx+1} & ${desc[bi]}$ & {s} & $[{aff(lo)},\\,{aff(hi)}]$ & {b} & {mu} & {"yes" if mir else "no"}\\\\')
lines.append(r'\bottomrule\end{longtable}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','paper','tabA_pieces.tex'),'w').write('\n'.join(lines))
# segments
pieces=[p for _,p in allp]
segs=segments(c,pieces)
L2=[r'\begin{longtable}{@{}llp{2.2cm}rp{4.6cm}l@{}}',r'\toprule class & range & pieces & mult. & constant terms (order 1; order 2) & segment sums\\\midrule']
grand={1:0,2:0}
for (rho,first,last,members) in segs:
    ids=[str(allp.index(next(x for x in allp if x[1] is p))+1) for p in members]
    Ct=sum(p[3] for p in members)
    tot={1:{},2:{}}
    for p in members:
        pe=poly_of_element(p,n)
        for o in (1,2):
            for d,v in pe[o].items(): tot[o][d]=tot[o].get(d,0)+v
    for o in (1,2):
        for d,v in tot[o].items():
            assert d==0 or sp.simplify(v)==0
    cnt=(last.expr()-first.expr())/4+1; rr=first.expr()+4*i_
    c1=sp.factor(sp.simplify(tot[1].get(0,0))); c2=sp.factor(sp.simplify(tot[2].get(0,0)))
    s1=sp.factor(sp.summation(c1.subs(r,rr),(i_,0,cnt-1))); s2=sp.factor(sp.summation(c2.subs(r,rr),(i_,0,cnt-1)))
    grand[1]+=s1; grand[2]+=s2
    L2.append(f'${rho}$ & $[{aff(first)},{aff(last)}]$ & {", ".join(ids)} & {Ct} & ${sp.latex(c1)}$;\\newline ${sp.latex(c2)}$ & ${sp.latex(s1)}$;\\newline ${sp.latex(s2)}$\\\\')
L2.append(r'\bottomrule\end{longtable}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','paper','tabA_segments.tex'),'w').write('\n'.join(L2))
# multiples and monomial
N=(n+1)/2; k=N-1
mono_total+= (2*N*N-4*k)+(4*k*k-4*k)-4-(1-n)
mc1=sum(mu*mult_coeffs(s)[1] for _,s,mu in mults_all); mc2=sum(mu*mult_coeffs(s)[2] for _,s,mu in mults_all)
mon1=mono_total/n; mon2=-mono_total/(2*n)
print('segment sums', sp.factor(sp.simplify(grand[1])), sp.factor(sp.simplify(grand[2])))
print('multiples:', [(desc[bi],s,mu) for bi,s,mu in mults_all])
print('mult contributions', sp.simplify(mc1), sp.simplify(mc2))
print('monomial total', sp.factor(sp.expand(mono_total)), ' contributions', sp.factor(sp.simplify(mon1)), sp.factor(sp.simplify(mon2)))
print('TOTAL order1', sp.simplify(grand[1]+mc1+mon1), ' order2', sp.simplify(grand[2]+mc2+mon2))
