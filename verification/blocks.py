from fractions import Fraction as Fr_
from collections import defaultdict
def AP(start,step,L): return [start+step*j for j in range(L)]
def blocks_Fhat(n,k):
    """return (num_exps, den_exps, mono) with Fhat2(n,k)*q^-4 = q^mono * prod_num(1-q^e)/prod_den(1-q^e)"""
    num=[]; den=[]; mono=0
    num+= [8*k+4]
    mono+= 2*n*n-4*k
    num+= AP(4,4,2*n)
    num+= AP(1,2,n)*4
    num+= AP(1-4*k,2,n)*2
    num+= AP(4*k+1,2,n)*2
    den+= [2*n-4*k-3]*2+[2*n-4*k-1]*2
    den+= AP(2,2,2*n)*2
    den+= AP(4,4,n)*2
    mono+= 4*k*k-4*k
    den+= AP(4,4,n+k)*2 + AP(4,4,n-k)*2
    num+= [4*n]*3 + [4*n]; den+=[8*n]   # (1-q^{4n})^3/(1+q^{4n}) = (1-q^4n)^4/(1-q^8n)
    num+= [4*n-2]
    num+= [4*n-4*k]*2
    mono+= -4
    return num,den,mono,1
def blocks_R(n):
    # R = eps q^{1-n} (1-q^n)^4/(1-q^{2n})
    return [n]*4,[2*n],1-n,(-1)**((n-1)//2)
def normalize(num,den,mono,sign):
    """convert negative exponents; return dict e->multiplicity (e>0), mono, sign"""
    mult=defaultdict(int)
    for e,s in [(e,1) for e in num]+[(e,-1) for e in den]:
        assert e!=0, 'zero factor'
        if e<0:
            # 1-q^e = -q^e (1-q^{-e})
            sign*= (-1)**(1 if s==1 else 1)
            mono+= s*e
            e=-e
        mult[e]+=s
    return mult,mono,sign
def analyse(n,k,c):
    a=normalize(*blocks_Fhat(n,k)); b=normalize(*blocks_R(n))
    mult=defaultdict(int)
    for e,v in a[0].items(): mult[e]+=v
    for e,v in b[0].items(): mult[e]-=v
    mono=a[1]-b[1]; sign=a[2]*b[2]
    V=0; rat=Fr_(sign)/c; Wc=Fr_(0); C=defaultdict(int); w=defaultdict(Fr_)
    for e,v in mult.items():
        if v==0: continue
        if e%n==0:
            s=e//n; V+=v; rat*=Fr_(-s)**v; Wc+=v*Fr_(s-1,2)
        else:
            r=e%n; C[r]+=v; w[r]+= -v*Fr_(e,n)
    Wc+=Fr_(mono,n)
    E=mono
    return dict(V=V,rat=rat,Wc=Wc,C=C,w=w,E=E)
def check(n,k,c):
    d=analyse(n,k,c)
    if d['V']!=0: return False,'V=%d'%d['V']
    C=d['C']; w=d['w']
    tot=set(C[r]+C[n-r] for r in range(1,n))
    if len(tot)!=1: return False,'C not symmetric'
    twoC=tot.pop()
    if twoC%2: return False,'2C odd'
    Cc=twoC//2
    if any(w[r]!=w[n-r] for r in range(1,n)): return False,'w not symmetric'
    # K = rat * prod_r (1-z^r)^{C_r} * z^E ;  prod_{r<n/2} (1-z^r)^{C_r}(1-z^{-r})^{C_{n-r}}
    #   = prod_{r<n/2} (1-z^r)^{2Cc} (-z^{-r})^{C_{n-r}} ; (1-z^r)^2 = (1-z^r)(1-z^-r)(-z^r) ; prod_{r<n/2}(1-z^r)(1-z^-r) = n
    E=d['E']; rat=d['rat']
    rat*=Fr_(n)**Cc
    for r in range(1,(n+1)//2):
        rat*=(-1)**(abs(Cc+C[n-r])); E+= r*Cc - r*C[n-r]
    if E%n!=0: return False,'zeta power %d'%(E%n)
    if rat!=1: return False,'value %s'%rat
    # W = Wc + (1/... already) + sum_r w_r h_r ; pairs h_r+h_{n-r} = -1
    W=d['Wc']+sum(-w[r] for r in range(1,(n+1)//2))
    if W!=0: return False,'W=%s'%W
    return True,'ok'
def special_ks(n):
    if n%4==3: return (n-3)//4,(3*n-1)//4
    return (n-1)//4,(3*n-3)//4
if __name__=='__main__':
    import sys
    bad=[]
    for n in range(7,402,2):
        k1,k2=special_ks(n)
        r1=check(n,k1,Fr_(-1,8)); r2=check(n,k2,Fr_(9,8))
        if not(r1[0] and r2[0]): bad.append((n,r1,r2))
    print('failures:',bad[:10], 'count',len(bad))
