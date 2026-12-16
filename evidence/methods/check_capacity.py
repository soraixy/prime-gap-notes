#!/usr/bin/env python3
"""Exact enclosure of hybrid early/ordinary costs on the frozen 37 reference."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
HERE=Path(__file__).resolve().parent
S=1<<80
E=1<<90
N=8192
R=Q(37,125)
sigma=Q('.49999')
ints=HERE/'pair37.txt'

def a(t):return (sigma-t)**2/2

def b(t,tau):return max(Q(0),tau-t)

def charge(t,theta,tau):
    return R*R/((1-theta)*a(t)+theta*b(t,tau))

def floor(x):
    return x.numerator*S//x.denominator
def ceil(x):
    return -floor(-x)

def integrate(F,M,I):
    lo=0;hi=0;K=0
    for i,w in enumerate(M):
        L=R*max(0,i-35)/N;H=R*i/N
        a,b=F(L,H)
        l,h=floor(a),ceil(b)
        lo+=l*w;hi+=h*w
        K=max(K,abs(l),abs(h))
    # Signed kernel: both denominator endpoints, then all corners.
    out=[Q(x,S*y) for x in (lo-K*E,hi+K*E) for y in (I-E,I+E)]
    return min(out),max(out)

def go():
    tau=Q('.24999')
    I,J,*M=map(int,ints.read_text().split())
    assert I>E and len(M)==N+1 and min(M)>-E
    M=[max(0,z) for z in M]  # l1 contraction towards nonnegative target
    def bound(theta):
        return integrate(lambda l,r:(charge(l,theta,tau),charge(r,theta,tau)),M,I)
    u=bound(Q(0))
    v=bound(Q(1,2))
    assert Q('.01350780327')<=u[0]<=u[1]<=Q('.01361358338')
    assert Q('.01200759189')<=v[0]<=v[1]<=Q('.01220126517')
    assert u[0]-v[1]>Q('.00130653')
    print('37-slot (width-168), ordinary:',list(map(float,u)))
    print('two channels:',list(map(float,v)), '; saving > 0.00130653')
    print('Conditional on the stated integer error budget of 2^90 ticks.')

if __name__=='__main__':
    go()
