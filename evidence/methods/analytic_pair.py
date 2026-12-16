#!/usr/bin/env python3
"""Bracket the closed two-port cap equation by rational log intervals."""
from fractions import Fraction as Q
from math import log

def logint(x,N=56):
    assert x>0
    if x<1:
        l,h=logint(1/x,N)
        return -h,-l
    m=0
    while x>2:
        x/=2
        m+=1
    def atanh(x):
        y=(x-1)/(x+1); a=y; t=Q(0)
        for j in range(N):t+=2*a/(2*j+1);a*=y*y
        return t,t+2*a/((2*N+1)*(1-y*y))
    l,h=atanh(x);a,b=atanh(Q(2))
    return l+m*a,h+m*b
def H(z):
    l,h=logint(z/(1-z))
    return 1+(1-z)*l,1+(1-z)*h
def mul(a,b):
    t=[v*w for v in a for w in b]
    return min(t),max(t)
def det(a,U):
    if U<=Q(1,2):
        l,h=logint((a+U)/a)
        return 1-h,1-l
    s=1-U;z=(a+s)/(1+2*a)
    l,h=H(z);r,t=mul(H(1-z),logint((a+s)/a))
    return l-t,h-r

def d0(a,U):
    if U<=.5:return 1-log((a+U)/a)
    z=(a+1-U)/(1+2*a)
    f=lambda v:1+(1-v)*log(v/(1-v))
    return f(z)-f(1-z)*log((a+1-U)/a)

if __name__=='__main__':
    for U in map(Q,['.35','.50','.65','.80','1']):
        # A numerical seed only. Both endpoints are proved by rational tests below.
        left,right=1e-8,3.
        for _ in range(75):
            a=(left+right)/2
            if d0(a,float(U))<0:left=a
            else:right=a
        m=int(a*10**10)
        lo,hi=Q(m,10**10),Q(m+1,10**10)
        assert det(lo,U)[1]<0<det(hi,U)[0]
        print('U',float(U),'sharp two-port coefficient',float(1+lo),float(1+hi))
    print('ANALYTIC-PAIR-CAP-CHECK-OK')
