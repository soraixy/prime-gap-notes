#!/usr/bin/env python3
"""Finite exact test of prime-conditional root re-centering and hybrid lifting."""
from itertools import product,combinations
from math import prod
from fractions import Fraction as Q
from collections import defaultdict

P=(7,11,13)
H=(0,2,6)
R=prod(P)
theta=Q(2,5)
prime_i,prime_j=0,1
q={p:Q(1,p-1) for p in P}
def roots(k):
    U={}
    for f in product(range(k+1),repeat=len(P)):
        row=tuple(prod(p for p,j in zip(P,f) if j==i+1)for i in range(k))
        U[row]=Q(prod(q[p] for p,f0 in zip(P,f) if f0))
    return U
U=roots(3)
D=roots(2)
F={r:Q(r[0]+2*r[1]+r[2]+1,17) if prod(r)<120 else Q(0) for r in U}
m=defaultdict(Q)
def qr(r):return Q(prod(q[p] for p in P if r%p==0))
for r,F0 in F.items():m[r[2]]+=F0*qr(r[0])*qr(r[1])

# Exact auxiliary masses with different support windows.
a=defaultdict(Q);b=defaultdict(Q)
for r,f in U.items():
    if prod(r)<=300:a[r[2]]+=qr(r[0])*qr(r[1])
for r,f in D.items():
    if prod(r)<=150:b[r[1]]+=qr(r[0])
avoid=Q(prod(p-1 for p in P),R)
C={u:(1-theta)*a[u]+theta*b[u]/avoid for u in m}
Y0={r:((1-theta)*m[r[2]]/C[r[2]] if C[r[2]] else 0) if prod(r)<=300 else 0 for r in U}
Y1={r:(theta*m[r[1]]/avoid/C[r[1]] if C[r[1]] else 0) if prod(r)<=150 else 0 for r in D}
for z in m:
    assert (sum(Y0[r]*qr(r[0])*qr(r[1]) for r in U if r[2]==z)+
            sum(Y1[r]*qr(r[0]) for r in D if r[1]==z))==m[z]
def sharp(F,cap):
    out=defaultdict(Q)
    for u,y in F.items():
        occ=[(p,j) for j,r in enumerate(u) for p in P if r%p==0]
        for flag in product((0,1),repeat=len(occ)):
            v=tuple(prod(p for (p,j),x in zip(occ,flag) if x and j==i) for i in range(len(u)))
            w=prod(((1+q[p]) if x else -q[p]**2) for (p,j),x in zip(occ,flag))
            out[v]+=w*y
    assert all(not y or prod(u)<=cap for u,y in out.items())
    return out
Z=sharp(Y1,150)
def amp(F,n,sh,cent=False):
    z=Q(0)
    for u,y in F.items():
        w0=Q(prod(q[p] for r in u for p in P if r%p==0))
        w=prod(1-(p-int(cent)) for p in P for j in range(len(sh))
                        if u[j]%p==0 and (n+sh[j])%p==0)
        z+=y*w0*w
    return z

old=nc=real=Q(0);hits=0
for n in range(R):
    b0=amp(Y0,n,H)
    b1=amp(Y1,n,H[1:])
    assert b1==amp(Z,n,H[1:],True)
    old+=b0*b0
    if all(n%p for p in P):
        nc+=b1*b1
        if all((n+H[1])%p for p in P):
            hits+=1
            v=amp(F,n,H)
            assert v==b0+b1 and v*v<=b0*b0/(1-theta)+b1*b1/theta
            real+=v*v
assert hits and old and nc
normal=nc/(R*avoid)
gram=Q(0)
for r,x in Z.items():
    for s,y in Z.items():
        T=prod(r)
        if T!=prod(s):continue
        rate=Q(1)
        for p in P:
            if T%p:continue
            i=next(i for i,t in enumerate(r) if t%p==0)
            j=next(i for i,t in enumerate(s) if t%p==0)
            rate*=int(i==j)-q[p]
        gram+=qr(T)*rate*x*y
assert normal==gram
assert real<=old/(1-theta)+nc/theta
print('eligible pair residue classes',hits,'conditional diagonal block equality',str(gram))
print('finite normalized pair/upper',float(real/R),float((old/(1-theta)+nc/theta)/R))
print('EXACT-CONDITIONED-LIFT-CHECK-OK')
