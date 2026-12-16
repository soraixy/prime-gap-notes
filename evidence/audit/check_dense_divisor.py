"""List thresholds, order-three shells and the counterexample in section 5."""
from fractions import Fraction as F

eps=F('1e-9')
v=F('.26248')
ladder=[eps/2]*4+[eps/2*2**j for j in range(24) for _ in range(2)]
assert sum(ladder)==F('.016777217')
factors=ladder+[F('.005802783')]+[F('.01')]*9+[F('.1499')]
assert len(factors)==63 and sum(factors)==v and 2*v<F('.52497')
def A(y):return sum(a for a in factors if a>=y)
assert A(F('.057'))<=F('.1997')
# At knots use the larger tail (all equal primes still counted).
for y in sorted(set([eps,F('.057')]+[z for z in factors if eps<=z<=F('.057')])):
    assert A(y)+F('1.5')*y<v
for theta in map(F,('.52496','.52498')):
    allowed_delta=F('1.5')*(F('.525')-theta)
    assert 2*F('.1499')>theta/2+allowed_delta
for w in map(F,('.49999','.5','.524971')):
    d=F('.524995')-w
    o=max(w-F('.5'),0)/2+F('.000001')
    assert w+F('.0000001')<=F('.5')+2*o-F('.000001')
    assert 0<d<F('.25')+o and 0<o<F(1,12)
    assert 240*o+80*d<3
    assert w+d>F('.52499')
assert F('.21479')+F('.02498')==F('.23977')
assert F('.23977')+F('.2852')==F('.52497')

for t,cap in (('.52496','.26254'),('.52497999','.26252001')):
    theta=F(t)
    # theta/2 + 1.5(.525-theta) is decreasing in theta.
    assert theta/2 + F('1.5')*(F('.525')-theta)==F(cap)<2*F('.1499')
assert max(factors)<=F('.15')
print('Section 5: 63 factors per list, order-three shell endpoints and both violations: PASS')
