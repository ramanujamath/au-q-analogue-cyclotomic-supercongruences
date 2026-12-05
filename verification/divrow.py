from blocks import blocks_Fhat, normalize
def ordd(n,k,d):
    a=normalize(*blocks_Fhat(n,k)); return sum(v for e,v in a[0].items() if e%d==0)
for n in [9,15,21,25,27,33,35,45,49,63,75,81,105]:
    out={}
    for d in range(3,n):
        if n%d: continue
        mins=min(ordd(n,k,d) for k in range(n))
        out[d]=mins
    print(n,'min Phi_d order along full row:',out)
