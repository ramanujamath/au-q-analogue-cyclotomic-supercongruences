from mpmath import mp, mpc, mpf, exp, pi, qp
mp.dps=30
def P(x,s,k):
    r=mpf(1)
    for j in range(k): r*=1-x*s**j
    return r
def term(k,q,B,C,D):
    BC=B*C; w=BC*D*D
    S1=(B+C)*(BC+D*D+BC*BC*D*D+BC*D**4); S2=(1+BC*BC+D**4+B*B*D*D+BC*D*D+C*C*D*D+BC*BC*D**4)
    Pn=(1+w*q**(4*k)*(1-q**2)-q**(1+6*k)*D*S1+q**(2+8*k)*w*S2-q**(3+14*k)*BC**2*D**5*S1+q**(2+12*k)*w*w*S2-q**(2+16*k)*w**4*(1-q**2)+q**(4+20*k)*w**5)
    num=q**(2*k*k)*w**k*Pn
    for x in [q*B/D,q*C/D,q*D/B,q*D/C,q*B*B*C*D,q*B*C*C*D,q*B*D**3,q*C*D**3]: num*=P(x,q**2,k)
    num*=P(q**4*w*w,q**4,2*k)
    den=(1-q**(2+4*k)*w)*(1+q**(4*k)*w)*P(q**2*w,q**2,2*k)**2
    for x in [q**4,q**4*BC*BC,q**4*B*B*D*D,q**4*w*w,q**4*C*C*D*D,q**4*D**4]: den*=P(x,q**4,k)
    return num/den
def S(n,q,a,d):
    return sum(term(k,q,a,1/a,d) for k in range((n+1)//2))
for n in [7,11]:
    z=exp(2j*pi/n)
    for d in [mpf('1.3'),mpf('0.6')]:
        vals=[]
        for a in [mpf('1.7'),mpf('2.9'),mpf('0.45')]:
            L=(1-a*d)*(1-a*d**3)*(a-d)*(a-d**3)
            vals.append(S(n,z,a,d)/L)
        print(n,d,[mp.nstr(v,8) for v in vals])
