# Explicit blocks of top/R as APs (start, step, length, sign) symbolic-ready, derived from blocks_Fhat(N, N-1) and blocks_R
from blocks import blocks_Fhat, blocks_R
def top_ratio_blocks(n):
    N=(n+1)//2; k=N-1
    a=blocks_Fhat(N,k); b=blocks_R(n)
    return a,b
if __name__=='__main__':
    # identify AP structure by grouping consecutive exponents in each block list as produced
    n=21; N=(n+1)//2; k=N-1
    import inspect, blocks
    print(inspect.getsource(blocks.blocks_Fhat))
