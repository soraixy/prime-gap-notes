#!/usr/bin/env python3
"""Exact feasible jointly optimized portfolio on the six-port positive control."""
from witness import witness,sm,times,psd,F,q,diag
from itertools import combinations
h,D,A,_,_=witness()
def mat(a,b,c):return [[q(a),q(b)],[q(b),q(c)]]
R=mat('.379694','.342163','.620306')
raw=[mat('.158507','.106173','.071118'),mat('.146265','.243351','.404879'),
     mat('.341113','.306659','.346933'),mat('.125872','.235990','.549189'),
     mat('.205194','.152501','.113339'),mat('.021831','.067854','.210898')]
B=[times(q('.99995'),sm(a,mat('.000002',0,'.000002')))for a in raw]
assert psd(R)and R[0][0]+R[1][1]==1
assert all(psd(b)for b in B)
for k in range(1,len(h)+1):
    for S in combinations(range(len(h)),k):
        if all(h[j]-h[i]>D for i,j in combinations(S,2)):
            assert psd(sm(R,times(-1,sm(*[B[i]for i in S])))),S
obj=lambda J:sum(a[i][j]*b[i][j]for a,b in zip(J,B)for i in range(2)for j in range(2))
exact=obj(A)
assert exact>q('1.0262')
eta=F(1,16);l=F(1,4);eps=q('.0001')
J=[sm(times(eta,a),times(eps,sm(mat(1,0,1),times(-eta/l,diag(a)))))for a in A]
angular=obj(J)
assert angular>q('.0641')
print('exact joint portfolio objective',str(exact),float(exact))
print('same portfolio after actual angular realization',str(angular),float(angular),'vs scalar cap .0628')
print('JOINT-PORTFOLIO-EXACT-OK')

