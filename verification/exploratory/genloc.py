from order3 import *
for n in [13,17,19]:
    N=(n+1)//2; m=N-1
    print('n=',n)
    for k in range(m):
        V,rat,C,mono,P,const=ratio_logs(*blocks_Fhat(N,k),*blocks_R(n),n)
        sums=[C.get(r,0)+C.get(n-r,0) for r in range(1,n)]
        base=max(set(sums),key=sums.count)
        dev={r:C.get(r,0)-C.get(n-r,0) for r in range(1,(n+1)//2) if C.get(r,0)+C.get(n-r,0)!=base}
        devfull={r: C.get(r,0)+C.get(n-r,0)-base for r in range(1,(n+1)//2) if C.get(r,0)+C.get(n-r,0)!=base}
        print('  k=',k,'V=',V,' pair-sum deviations at r (r<n/2):',devfull, '  (4k+2)%n=',(4*k+2)%n, ' (4k+1,4k+3)%n:',((4*k+1)%n,(4*k+3)%n))
