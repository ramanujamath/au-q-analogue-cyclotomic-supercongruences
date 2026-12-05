import sympy as sp
from fractions import Fraction as Fq
from symbeng import *
from vii_symb import mid_sym_blocks
zz,NN,xx,ww=sp.symbols('z n x w')
h=Fq(1,2)
def ap_split(al,be,st,ga,de,mu,n):
    """AP start al*n+be step st length ga*n+de possibly crossing 0 (odd exponents). return list of specs"""
    # find number of negative terms: j < (-(al n+be))/st  -> count = ceil(-(al n + be)/st)
    import math
    out=[]
    # we know specific forms; compute negative count symbolic: (-(al*n+be))/st with al,be giving integer when st=2 & odd parity
    negA=Fq(-al,st); negB=Fq(-be,st)   # count = negA*n + ceil(negB) handled by caller
    return negA,negB
def row_blocks(kA,kB):
    """row term -R(n,k)F(n,k) divided by R_B, with k = kA*n + kB (kA in {0,1/2}); returns blocks excluding Ptilde,D, plus mono(n) callable, extra mults"""
    B=[]
    # (q^{1-2k};q^2)_n^2 : start 1-2k = (-2kA) n + (1-2kB); length n ; may cross 0
    s_al=-2*kA; s_be=1-2*kB
    if s_al==0 and s_be>0:
        B.append((0,s_be,2,1,0,+2))
    else:
        # negative part: exponents s..-1 : count = (-(s))/2 + 1/2 = (2kA n + 2kB -1 +1)/2 = kA n + kB ; positive part: 1 .. 2n-1-2k
        B.append((s_al,s_be,2,kA,kB,+2))                  # negative piece, length kA n + kB
        B.append((0,1,2,1-kA,-kB,+2))                     # positive piece length n - (kA n + kB)
    B.append((2*kA,1+2*kB,2,1,0,+2))                      # (q^{1+2k};q^2)_n^2
    B.append((0,1,2,1,0,+2))                              # (q;q^2)_n^2
    B+= [(4,2,1,0,1,-1),(0,2,2,2,0,-1),(0,2,2,1,0,-2)]
    B.append((2*kA,2+2*kB,2,1,0,-1))                      # (q^{2+2k};q^2)_n den
    if not(kA==0 and kB==0):
        B.append((0,1,2,kA,kB,+1))                        # (q;q^2)_k
        B.append((-2*kA,1-2*kB,2,kA,kB,-1))               # 1/(q^{1-2k};q^2)_k (negative block)
        B.append((0,2,2,kA,kB,-1))                        # 1/(q^2;q^2)_k
    B.append((0,2,2,1-kA,-kB,-1))                         # 1/(q^2;q^2)_{n-k}
    # R(n,k) parts (row term = -R F ; R has leading minus => + overall), B=q^{2k}
    # X-B = -q^{2k}(1-q^{2n-2k})
    B.append((2-2*kA,-2*kB,1,0,1,+1))
    # 1+qB = (1-q^{4k+2})/(1-q^{2k+1})
    B.append((4*kA,4*kB+2,1,0,1,+1)); B.append((2*kA,2*kB+1,1,0,1,-1))
    B.append((2,0,1,0,1,+3))                              # (1-X)^3
    B.append((4,0,1,0,1,+1)); B.append((2,0,1,0,1,-1))    # 1+X
    B.append((4,2,1,0,1,+1)); B.append((2,1,1,0,1,-1))    # 1+qX
    # (X/q-B)^2 = q^{4k}(1-q^{2n-1-2k})^2  (2n-1-2k>0 for our k)
    B.append((2-2*kA,-1-2*kB,1,0,1,-2))
    # / R_B
    B+= [(1,0,1,0,1,-2),(0,1,1,2,-1,-1),(0,1,1,1,-1,+1),(0,1,1,1,0,+1)]
    def mono(n):
        k=kA*n+kB
        mo=n*n            # q^{n^2} of F
        # negative pieces' monomials handled by analyse
        mo+= 2*k          # B
        mo+= 2*k          # from X-B
        mo+= -1           # 1/q
        mo+= -4*k         # (X/q-B)^2
        mo+= -sp.Rational(1,2)*(1-n)   # / q^{(1-n)/2}
        return mo
    sign=(-1)  # (-1)^n * [ -R leading minus... ] determined below numerically
    return B,mono
