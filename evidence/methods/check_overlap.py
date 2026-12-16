"""Outward interval tests for the charged determinant in the overlap regime.

These sample brackets check formulas in Theorem 1. They do not replace
the proof for general U or prove an asymptotic by extrapolation.
"""
from fractions import Fraction as F
from analytic_pair import logint

# Rational intervals on a fixed 2^-130 grid. The short arithmetic
# path imposes no precision assumption: every operation rounds out.
S = 1 << 130


class Interval:
    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = F(hi) if hi is not None else lo
        assert lo <= hi
        self.lo = F((lo*S)//1, S)
        self.hi = F(-((-hi*S)//1), S)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        z = interval(other)
        return Interval(self.lo + z.lo, self.hi + z.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        z = interval(other)
        values = [x*y for x in (self.lo, self.hi) for y in (z.lo, z.hi)]
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return interval(other) / self


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def log(x):
    return Interval(*logint(F(x)))


def determinant(u, alpha, b):
    a, s, d = 1-u, 1+2*b, 2*u-1
    z = (a+b)/s
    ell, g = log((u+b)/(a+b)), log((a+b)/b)
    h = 1+z*ell
    p = g + ell/h
    q = F(1, 2) - b*g + (a-b)*ell/(2*h)
    beta = a*a/2 + s*d/4 + ((a-b)/(2*h))*(d/2+s*z*(1-z)*ell) - b*q
    k = 2*alpha/(1+b+alpha/2)
    assert (1+k*(p-2*q+beta)).lo > 0
    return 1+k*(beta-2*q+q*q)+p*(-1+k*(1-beta))


if __name__ == "__main__":
    for s in (".50", ".65", ".80", "1"):
        u = F(s)
        alpha = F(1, 2)
        a = 1-u
        if a == 0:
            beta, q = Interval("1/4"), Interval("1/2")
        else:
            ell = log(u/a)
            beta = (u+a*ell)/(4*(1+a*ell))
            q = (1+2*a*ell)/(2*(1+a*ell))
        critical = 2/(3-4*beta)
        assert critical.lo > alpha
        kc = 4*critical/(2+critical)
        slope = (1-beta)*8/((2+critical)*(2+critical))
        coef = kc*(1-q)*(1-q)/slope
        simplified = 2*critical*critical*(1-q)*(1-q)
        delta = coef - simplified
        assert delta.lo <= 0 <= delta.hi and delta.hi-delta.lo < F("1e-30")
        if a == 0:
            assert critical.lo <= 1 <= critical.hi
            assert coef.lo <= F(1, 2) <= coef.hi
        left, right = F(1, 2**20), F(1)
        assert determinant(u, alpha, left).hi < 0
        assert determinant(u, alpha, right).lo > 0
        for _ in range(31):
            b = (left+right)/2
            det = determinant(u, alpha, b)
            if det.hi < 0:
                left = b
            else:
                assert det.lo > 0
                right = b
        assert 0 < right-left < F("5e-10")
        print(f"U={s}, alpha=1/2: bracket for M-1 strictly inside ({left}, {right})")
    print("CHARGED-OVERLAP-TESTS-OK")
