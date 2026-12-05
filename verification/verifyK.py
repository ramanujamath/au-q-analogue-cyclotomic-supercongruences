from local import term_series
from blocks import blocks_Fhat, blocks_R
from mpmath import mp, exp, pi
mp.dps=40
worst=0
for n in [17,19,21,23,25,27,33,35,45,49]:
    z=exp(2j*pi/n); N=(n+1)//2; m=N-1
    VR,sR=term_series(*blocks_R(n),n,z); KR=sR[0]
    for k in range(m):
        V,s=term_series(*blocks_Fhat(N,k),n,z)
        y=z**(4*k+2); T=y*(1+y)/(1-y)**3
        err=abs(s[0]/KR-(-4)*T); worst=max(worst,err)
        assert V==6
print('max |K_k/K_R + 4T| over all k, n in list:',mp.nstr(worst,3))
