"""Finite consistency checks for the scale refinement. Requires mpmath 1.3."""
from math import isqrt, prod
import mpmath as mp


def ceil_log(base, a):
    """Least j such that base**j >= a. No floating-point rounding."""
    k = 0
    while a > 1:
        a = (a + base - 1) // base
        k += 1
    return k


def scales(base, a, lengths):
    return prod(1 + 2 * ceil_log(base, 2 * a * l) for l in lengths)


def comparison(lengths, precision, mass):
    d = len(lengths)
    t = precision + mass + d + 32
    a = 1 << ceil_log(4, 4 * t)
    n_old, n_new = (scales(r, a, lengths) for r in (2, t))
    assert n_old * 4**d >= (t.bit_length() - 1)**d * n_new
    assert n_old <= (2 * t.bit_length())**d * n_new
    lam = precision + mass + 5 * d + ceil_log(2, n_old) + 32
    p = 16 * 1024 * lam
    r = p + mass + 20 * d + 32
    den = 8 * r * isqrt(r)
    j = 8 * r**2
    assert r >= t and den**2 >= 16 * r**3 and j**2 >= r * den**2
    return n_old, n_new


def numerical_check():
    # Deliberately tiny parameters compared to the full precision schedule.
    # Directly sum all positive half-integer frequencies using the sine symmetry.
    mp.mp.dps = 90
    r = t = 32
    den, j = 8 * r * isqrt(r), 8 * r**2
    coeffs = [2 * mp.exp(-mp.pi * (mp.mpf(k) / (2 * den))**2) / (mp.pi * k)
              for k in range(1, 2 * j, 2)]
    def f(x):
        return mp.erf(mp.sqrt(mp.pi)*x) / 2
    def grid(x):
        v = mp.pi * x / den
        return mp.fsum(c * mp.sin((2*k+1)*v) for k, c in enumerate(coeffs))
    errors = []
    for x in (mp.mpf(0), mp.mpf(1)/64, mp.mpf(1)/4, mp.mpf(-1)/3,
              mp.mpf(1), mp.sqrt(r), -mp.sqrt(r), mp.mpf(32)):
        for u, v in ((t*x, x), (x, x-1)):
            err = abs((grid(u)-grid(v)) - (f(u)-f(v)))
            errors.append(err * mp.exp(-2 * mp.pi * x*x))
    assert max(errors) < mp.mpf(2)**(-2*r)
    print("grid comparisons", len(errors), "largest damped discrepancy", mp.nstr(max(errors), 6))


if __name__ == "__main__":
    for d in (1, 2, 8, 32, 128):
        for bits in (0, 1, 4, 8, 17, 127, 256, 320, 511):
            for m in (1, 65, 144, 1024, 65536):
                comparison([2**bits] * d, m, d+1)
    print("225 schedule checks passed")
    old, new = comparison([2**127] * 8, 144, 4)
    print("synthetic 8-axis illustration with M=144, b=4 and lengths 2^127")
    print("dyadic groups", old, "coarse groups", new)
    numerical_check()
