#!/usr/bin/env python3
"""Exact rational brackets for the U<=1/2 soft pair spectrum."""
from fractions import Fraction as Q
from analytic_pair import logint,mul

def A(U,b,a):
    lam=1+a
    k=2*b/(lam+b/2)
    l,h=logint(1+U/a)
    I1=((1+a)*l-U,(1+a)*h-U)
    I2=((1+a)**2*l-(2+a)*U+U*U/2,(1+a)**2*h-(2+a)*U+U*U/2)
    f,g=mul((l-1,h-1),(1+k*I2[0],1+k*I2[1]))
    c,d=mul(I1,I1)
    return f-k*d,g-k*c

if __name__=='__main__':
    for u,b,l,h in (('.2','.5','.00651078891','.00651078896'),
                     ('.35','.5','.02872700273','.02872700279'),
                     ('.5','.70','.00824101145','.00824101152'),
                     ('.5','.75','.00042876655','.00042876663'),
                     ('.5','.78','.0000000307','.0000000311')):
        U,j,l,h=map(Q,(u,b,l,h));ab=2/(3-2*U**2)
        assert j<ab
        assert A(U,j,l)[0]>0>A(U,j,h)[1]
        print('U',u,'pair fee',b,'gain over one slot',[float(l),float(h)],'critical fee',float(ab))
    print('SOFT-PAIR-THRESHOLD-CHECK-OK')
