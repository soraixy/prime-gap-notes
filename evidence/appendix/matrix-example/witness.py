#!/usr/bin/env python3
"""Exact rational matrix packing gap for a unit interval graph and angular modes."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
def q(x): return F(str(x))
def sm(*A):return [[sum(B[i][j] for B in A) for j in range(len(A[0]))] for i in range(len(A[0]))]
def times(c,A):return [[c*x for x in row] for row in A]
def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def ot(v):return [[x*y for y in v] for x in v]
def kr(C,A):return [[C[i][j]*A[s][t] for j in range(len(C)) for t in range(len(A))] for i in range(len(C))for s in range(len(A))]
def Ray(M,w):return sum(x*y*M[i][j] for i,x in enumerate(w) for j,y in enumerate(w))/sum(x*x for x in w)
def psd(A):
    assert A[0][1]==A[1][0]
    return A[0][0]>=0 and A[1][1]>=0 and A[0][0]*A[1][1]>=A[0][1]**2
def valid(C,H,D):
    for k in range(1,len(H)+1):
        for S in combinations(range(len(H)),k):
            if all(H[j]-H[i]>D for i,j in combinations(S,2)):
                assert psd(sm(eye(2),times(-1,sm(*[C[i] for i in S])))),S
    assert all(psd(c) for c in C)
def cliques(H,D):
    choices=[tuple(i for i,x in enumerate(H) if z<=x<=z+D) for z in H]
    return [x for x in choices if not any(set(x)<set(y) for y in choices)]
def cap(J,H,D,L):
    for S in cliques(H,D):
        assert psd(sm(times(L,eye(2)),times(-1,sm(*[J[i] for i in S])))),S
def diag(J):
    return [[J[i][i] if i==j else 0 for j in range(len(J))] for i in range(len(J))]
def witness():
    H=(0,12,24,162,174,186); D=158
    for p in (2,3,5): assert len({h%p for h in H})<p
    U=[(7162,0),(2386,8559),(3513,1819),(0,3830),(9157,1217),(0,8728)]
    A=[times(q('.999'),ot([F(x,10000) for x in u])) for u in U]
    triples=[(35355,33288,31343),(64031,13642,2907),(57920,29048,37820),(64046,-27599,14687),(27085,14526,7791),(35807,-9721,2639)]
    C=[sm(times(q('.998')/100000,[[a,b],[b,d]]),times(q('.0003'),eye(2))) for a,b,d in triples]
    valid(C,H,D)
    cap(A,H,D,F(1))
    w=[F(x,10000) for x in (5272,7905,3084,455)]
    direct=Ray(sm(*[kr(c,a) for c,a in zip(C,A)]),w)
    assert direct>q('1.0128')
    print('nonnegative finite kernels, scalar <=1, matrix exact quotient',str(direct),float(direct),flush=True)
    return H,D,A,C,w

def angular(H,D,A,C,w):
    eta=F(1,16);l=F(1,4);eps=q('.0001');dim=len(H)
    # Long boxes have two successive intervals of length l in their long
    # coordinate, one assigned to each profile; all other sides have length
    # eps. Their coordinate erasure projections have disjoint supports.
    assert 2*l+(dim-1)*2*(dim+2)*eps<1
    core=[times(eta/l,diag(a)) for a in A]
    fillers=sm(eye(2),times(-1,sm(*core)))
    assert all(fillers[r][r]>0 for r in range(2))
    J=[sm(times(eta,a),times(eps,sm(eye(2),times(-1,g)))) for a,g in zip(A,core)]
    scalarupper=eta+3*eps
    cap(J,H,D,scalarupper)
    matrix=Ray(sm(*[kr(c,a) for c,a in zip(C,J)]),w)
    assert matrix>q('.06330')>scalarupper
    print('actual simplex erasure, positive disjoint modes, scalar cap',float(scalarupper),
          'matrix quotient',float(matrix),'ratio over scalar cap',float(matrix/scalarupper),flush=True)

if __name__=='__main__':
    angular(*witness())
    print('MATRIX-INTERVAL-EXACT-WITNESS-OK')

