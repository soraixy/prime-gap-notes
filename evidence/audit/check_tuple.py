"""Rebuild A.182 and the A.80 exact pivots from the transcribed tables."""
import json
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations

ROOT=Path(__file__).resolve().parent
primes=(2,3,5,7,11,13,17,19,23,29,31)
rr=(1,1,4,3,5,1,7,9,11,5,13)
T=list(range(163))
for p,r in zip(primes,rr):T=[s for s in T if s%p!=r]
assert len(T)==36 and T[0]==0 and T[-1]==162 and T[-2]==158
assert all(len({s%p for s in T})<p for p in primes)
assert [z for z in combinations(T,2) if z[1]-z[0]>160]==[(0,162)]
assert [z for z in combinations(T,2) if z[1]-z[0]>158]==[(0,162),(2,162)]
print('A.182: slots',len(T),'; first 35 span',T[34]-T[0])
print('strict A.193 balance',F('.99847577')-F('.000609')-F('.997790'))
assert F('.99847577')-F('.000609')-F('.997790')==F('.00007677')

# Tables 6-13 (symmetric Q) and 14-15 (skew V); units of 10^-15.
data=json.loads((ROOT/'tables.json').read_text())
assert data['source_sha256']=='779280bbbbdc387b28b7aa933ca86c571022e701741b614d5c46d4bc7c62f228'
qt,vt=data['Q'],data['V']
assert len(qt)==1275 and len(vt)==300 and all(type(z) is int for z in qt+vt)
it=iter(qt); Q=[[F(0) for _ in range(50)] for _ in range(50)]
for i in range(50):
    for j in range(i,50):Q[i][j]=Q[j][i]=F(next(it),10**15)
it=iter(vt); V=[[F(0) for _ in range(25)] for _ in range(25)]
for i in range(25):
    for j in range(i+1,25):
        V[i][j]=F(next(it),10**15); V[j][i]=-V[i][j]

A=[[F(v,10**5) for v in row] for row in [[-99255,-4154],[7767,8883]]]
D=[[F(v,10**3) for v in row] for row in [[44526,-32487],[-32487,46486]]]
J=[[1,0],[0,-1]]
def mm(M,N):
    return [[sum(a*b for a,b in zip(r,c)) for c in zip(*N)] for r in M]
for u in [0,1]:
    du=F([338143489,1011470467][u]*10**15)
    H=[[D[i][j]-u*J[i][j] for j in range(2)] for i in range(2)]
    C=[[A[i][j]+u*J[i][j] for j in range(2)] for i in range(2)]
    det=H[0][0]*H[1][1]-H[0][1]*H[1][0]
    assert H[0][0]>0 and det>0
    inv=[[H[1][1]/det,-H[0][1]/det],[-H[1][0]/det,H[0][0]/det]]
    S=mm(mm(C,inv),list(zip(*C)))
    W=[row[:] for row in Q]
    for i in range(25):
        for j in range(25):
            W[i][j+25]-=u*V[i][j]
            W[j+25][i]-=u*V[i][j]
    for a,i in enumerate([0,25]):
        for b,j in enumerate([0,25]): W[i][j]-=S[a][b]+u*J[a][b]
    W=[[z*du for z in row] for row in W]
    assert all(z.denominator==1 for row in W for z in row)
    W=[[int(z) for z in row] for row in W]
    prev=1; pvs=[]
    for i in range(50):
        pivot=W[i][i]
        assert pivot>0
        pvs.append(10**16*pivot//(prev*int(du)))
        for j in range(i+1,50):
            for l in range(i+1,50):
                num=pivot*W[j][l]-W[i][l]*W[j][i]
                assert num%prev==0
                W[j][l]=num//prev
        prev=pivot
    ans=[min(pvs[i:i+10]) for i in range(0,50,10)]
    assert ans==[[1321,1428,1880,1011,1113],[1319,1427,1879,1118,1274]][u]
    print('independently reconstructed A.80 exact pivots',u,ans)
