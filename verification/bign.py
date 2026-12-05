from local import *
import sys
for n in [31,35,37,41,45,53,61,63,71]:
    t=S_minus_R(n)
    worst=max(abs(c) for c in t[:7]); nxt=abs(t[7])
    print(n,'max|coef x^0..x^6| =',mp.nstr(worst,3),'  |x^7| =',mp.nstr(nxt,3)); sys.stdout.flush()
