"""Finite exact checks of identities in Sections 7, 8, 10 and 14.

Use integer Laurent polynomials in z and r, modulo z^(2q)+1, so that
z can stand for any node exp(i theta_k). These tests use no floating
point numbers and do not certify inequalities for arbitrary q.
"""
from collections import defaultdict
from fractions import Fraction as F


def test(q):
    def zero(terms):
        # A triple (a, j, n) denotes a*r^j*z^n.
        coeff = defaultdict(int)
        for a, j, n in terms:
            u, l = divmod(n, 2*q)
            coeff[j, l] += -a if u % 2 else a
        assert all(c == 0 for c in coeff.values()), (q, dict(coeff))

    # Section 7. The phase cancellation follows from z^(2q)=-1.
    # After multiplying -Re[(-1)^k*z^q*(1-r/z)] by 2i its
    # numerator is r*(z-z^-1), using (-1)^k=-i*z^q.
    zero([(-1, 0, 2*q), (-1, 0, 0), (1, 1, 2*q-1), (1, 1, 1),
          (-1, 1, 1), (1, 1, -1)])

    # Section 8. Twice (-1)^k sin(n theta_k) = -z^q(z^n-z^-n).
    def sine(n, a=1, j=0):
        return [(-a, j, q+n), (a, j, q-n)]
    zero(sine(q+1, -1) + sine(q, 1, 1)
         + [(-2, 1, 0), (1, 0, 1), (1, 0, -1)])    # plus
    zero(sine(q) + sine(q-1, -1, 1)
         + [(-2, 0, 0), (1, 1, 1), (1, 1, -1)])    # minus

    # At the cancelling ends, divide each angular derivative by
    # -(q+1) or -(q-1) before reduction (skip the latter at q=1).
    # 2 i (-1)^k cos(n theta_k) = z^q(z^n+z^-n).
    for eps in (1, -1):
        n = q+eps
        if n:
            zero([(1, 0, q+n), (1, 0, q-n), (eps, 0, 1), (-eps, 0, -1)])

    # Section 10. Multiply the folded sine sum by
    # (1-r*z)(1-r/z). The remaining numerator must be
    # (1+r^(2q))*(z-z^-1).
    terms = []
    for k in range(1, q+1):
        for j in ([k-1, 2*q-k-1] if k < q else [k-1]):
            for sign in [-1, 1]:
                n = sign*k
                terms.extend([(sign, j, n), (sign, j+2, n),
                              (-sign, j+1, n+1), (-sign, j+1, n-1)])
    for j in [0, 2*q]:
        terms.extend([(-1, j, 1), (1, j, -1)])
    zero(terms)


def rounding(q):
    # Discrete Stieltjes analogue of the rounding correction on
    # radii 2^k. Two alternating signs, and arbitrary rational sizes.
    a = [F((-1)**k*(k+3)**5, 13+k) for k in range(1, 81)]
    exact = [F(0), F(0)]
    err = []
    for x in a:
        exact[x < 0] += abs(x)
        err.append((int(exact[0])-int(exact[1]))-(exact[0]-exact[1]))
    d = [y-x for x, y in zip([0]+err, err)]
    scale = [F(1, 2**(q*k)) for k in range(1, len(a)+1)]
    correction = sum(t*b for t, b in zip(scale, d))
    target, rounded = F(1), 1-correction/q
    for x, b, t in zip(a, d, scale):
        assert abs(target-rounded) <= 2*t/q
        target += t*x/q
        rounded += t*(x+b)/q
    assert rounded == target


if __name__ == '__main__':
    for q in range(1, 257):
        test(q)
    for q in [1, 2, 3, 8, 19]:
        rounding(q)
    print('Exact node checks for q=1..256 and five rounding tests passed.')
