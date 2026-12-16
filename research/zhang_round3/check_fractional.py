"""Finite checks for the integer packing underlying fractional-clock.md."""
from decimal import Decimal as D, getcontext
from itertools import product
from math import comb, factorial, prod
from random import Random


def project(z, t, s, R):
    coeff = [comb(s, a) * R**(s-a) for a in range(s+1)]
    return [sum(c*z[j+a] for a, c in enumerate(coeff)) for j in range(t)]


def kernel(t, s, R):
    p = t+s
    result = []
    for i in range(s):
        roots = [*range(i), *range(t+i+1, p)]
        denominator = prod(i-a for a in roots)
        v = [0]*p
        for j in range(i, t+i+1):
            numerator = (-R)**(j-i)*prod(j-a for a in roots)
            v[j], rem = divmod(numerator, denominator)
            assert rem == 0
        assert project(v, t, s, R) == [0]*t
        assert v[i] == 1 and not any(v[:i]) and not any(v[t+i+1:])
        assert abs(v[t+i])*comb(p-i-1, s-i-1) == R**t*comb(t+i, i)
        assert 1 <= abs(v[t+i]) <= 2**p*R**t
        result.append(v)
    assert prod(abs(v[t+i]) for i,v in enumerate(result)) == R**(t*s)
    return result


def reduce_lift(z, basis, t):
    for i in reversed(range(len(basis))):
        v = basis[i]
        h = v[t+i]
        q = (z[t+i] // abs(h)) * (1 if h > 0 else -1)
        z = [x-q*y for x,y in zip(z, v)]
        assert 0 <= z[t+i] < abs(h)
    return z


def lift(w, s, R, first, basis):
    t = len(w)
    z = first.copy()
    for j in range(t):
        z.append(w[j]-sum(comb(s,a)*R**(s-a)*z[j+a] for a in range(s)))
    z = reduce_lift(z, basis, t)
    assert project(z, t, s, R) == w
    assert max(map(abs, z)) <= 2**(t+s+1)*R**t
    return z


def test_pairs():
    count = 0
    for R in range(2, 8):
        for x,y in product(range(-R**3, R**3+1), repeat=2):
            h3 = (y-R*x) % (R*R)
            h2 = (y-h3)//R
            h1 = (x-h2)//R
            assert R*h1+h2 == x and R*h2+h3 == y
            assert max(abs(h1), abs(h2), h3) <= 3*R**2
            count += 1
    print("Signed pairs reconstructed exactly", count)


def test_blocks():
    rng = Random(20261216)
    checks = axes = 0
    for t in range(1,11):
        for s in range(1,t+1):
            p = t+s
            R = factorial(p)**2 * (1+rng.randrange(9))
            W = R**p
            basis = kernel(t, s, R)
            for it in range(100):
                w = [rng.randint(-W, W) if it >= 3 else [0,-W,W][(j+it)%3]
                     for j in range(t)]
                z = lift(w, s, R, [0]*s, basis)
                z2 = lift(w, s, R, [rng.randint(-W,W) for _ in range(s)], basis)
                assert z == z2
                assert all(0 <= z[t+i] < abs(v[t+i]) for i,v in enumerate(basis))
                for j,u in enumerate(w):
                    b = 2*rng.randint(0,100)+1
                    m,n,x = (rng.randint(-1000,1000) for _ in range(3))
                    k = u-b*m
                    k2 = sum(comb(s,a)*R**(s-a)*z[j+a] for a in range(s+1))-b*m
                    assert k == k2
                    assert (b*m+k)*x == sum(comb(s,a)*R**(s-a)*(z[j+a]*x)
                                            for a in range(s+1))
                    assert m*(m-1)+n*(n+1)+2*n*k == m*(m-1)+n*(n+1)+2*n*k2
                    axes += 1
                checks += 1
    print("General blocks from two different unrestricted lifts", checks)
    print("Signed coordinates with angle and energy checks", axes)


def test_clock():
    getcontext().prec = 58
    a, b = D("1.45"), D("1.5")
    def f(m):
        return (8*m*m-12)**2*(18*m+6)-9*(16*m*m+40*m+24)
    assert f(a) < 0 < f(b)
    for _ in range(140):
        m = (a+b)/2
        if f(m) < 0:
            a = m
        else:
            b = m
    def coefficient(m):
        a0, a1, d0 = 9+3/m,4+6/m,2+2*m
        c, u = (2*a0).sqrt(), (a0*d0/a1).sqrt()
        analytic = (a0+a1*u)/c+(1+d0/u)*c/2
        assert analytic > 14*(1+u)/c
        assert abs(analytic - (18+6/m).sqrt() - (16*m+40+24/m).sqrt()) < D("1e-49")
        return analytic
    assert coefficient(m) < coefficient(D("1.5")) < coefficient(D(2))
    assert abs(coefficient(D(2))-3*D(21).sqrt()) < D("1e-49")
    print("Numerical minimizer", round(m, 25))
    print("Leading coefficient", round(coefficient(m), 25))
    print("Two-angle coefficient", round(coefficient(D("1.5")), 25))


if __name__ == "__main__":
    test_pairs()
    test_blocks()
    test_clock()
