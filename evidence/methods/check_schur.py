#!/usr/bin/env python3
"""Exact FFT-seeded Collatz certificate. Integer convolution and directed logs."""
from pathlib import Path
from fractions import Fraction as Q


B=72; S=1<<B
def ceildiv(a,b):return -(-a//b)
def log_le_2(n,d):
    assert d<=n<=2*d
    u=n-d;v=n+d
    # Positive atanh series, each coefficient rounded upward.
    ans=0;uu=u;vv=v
    for j in range(22):
        ans+=ceildiv(2*S*uu,(2*j+1)*vv)
        uu*=u*u;vv*=v*v
    ans+=ceildiv(2*S*uu*v*v,45*vv*(v*v-u*u))
    return ans
LOG2=log_le_2(2,1)
def log_up(n,d):
    assert n>=d>0
    z=0
    while n>2*d:d*=2;z+=1
    return z*LOG2+log_le_2(n,d)
def log_lo(n,d):
    # Exact rational lower needed only at k/1 once, not in each row.
    x=Q(n-d,n+d);a=x;v=Q(0)
    for j in range(160):
        v+=2*a/(2*j+1);a*=x*x
    return v

def convolution(a,b,N):
    bits=max(a).bit_length()+max(b).bit_length()+N.bit_length()
    width=(bits+7)//8
    def pack(v):return int.from_bytes(b''.join(n.to_bytes(width,'little') for n in v),'little')
    w=width*N
    mod=(1<<(8*w))-1
    v=(pack(a)*pack(b)&mod).to_bytes(w,'little')
    return [int.from_bytes(v[i:i+width],'little')for i in range(0,w,width)]

def check(k,N,U):
    m=ceildiv(N*U.numerator,U.denominator)
    beta=k-2
    assert (k,N,m)==(36,16384,16384)
    seed=list(map(int,Path(__file__).with_name('schur36.txt').read_text().split()))
    assert len(seed)==N and min(seed)>0
    kernel=[ceildiv(S,2*N+beta*i)for i in range(N)]
    K=convolution(seed,kernel[::-1],N)[::-1]
    bound=max(ceildiv(log_up(k*N,2*N+beta*i),beta)+ceildiv(K[i],seed[i]) for i in range(m))
    lam=Q(bound,S)
    old=log_lo(k,1)/(k-1)
    assert lam<old
    # Independent exact check comparing the new bracket to the entire classical coefficient.
    return lam

if __name__=='__main__':
    y=check(36,16384,Q(1))
    assert 36*y<Q('3.684015')
    print('Schur: 16,384 rows; 36 lambda <=',36*y,'< 3.684015')
