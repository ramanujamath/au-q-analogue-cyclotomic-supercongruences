from phi7 import *
import phi7
# print chosen a for primes to see canonical value
import io
def a_values(n):
    N=(n+1)//2; m=N-1; out=[]
    for k in range(m):
        V,rat,C,mono,_,_=ratio_logs(*blocks_Fhat(N,k),*blocks_R(n),n)
        out.append(None)
    return out
for n in [7,11,13,17,19,23,25,29,31,37,41,43,47,49,53,55,59,61,65,67,71,73,77,79,83,85,89,91,95,97,101]:
    print(n,phi7_check(n))
