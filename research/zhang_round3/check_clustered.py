"""Finite interpolation and conditional-carry examples, in integer arithmetic.

This checks identities, including zero nodes, on one small polynomial.
It does not test any claim about asymptotic prime distribution.
"""

from collections import Counter
from itertools import count
from math import isqrt, prod

M = 9
PERIODS = (5, 7, 8, 10)
# Coefficients in order of increasing degree.
PHI = {5: [1] * 5, 7: [1] * 7, 8: [1, 0, 0, 0, 1], 10: [1, -1, 1, -1, 1]}
N = sum(len(PHI[m]) - 1 for m in PERIODS)
XS = tuple(range(-1, 9))


def mul(f, g):
    out = Counter()
    for (a, b), c in f.items():
        for (u, v), d in g.items():
            out[a + u, b + v] += c * d
    return out


def direct():
    # U=1+tX and V is the coefficient lift of U^-1 modulo (9,t^4).
    # Positive shifts are performed before any sampling or integer lifting.
    u = {(0, 0): 1, (1, 1): 1}
    v = {(i, i): (-1) ** i % M for i in range(4)}
    assert all(c % M == (a == b == 0) for (a, b), c in mul(u, v).items() if a < 4)
    out = Counter()
    for z in range(-1, 2):
        e = z * z + 3 * z + 4
        term = {(e, 0): 1 if z == 0 else -2}
        for _ in range(z + 2):
            term = mul(term, u)
        out.update(mul(mul(term, v), v))
    assert all(a < N and b < len(XS) for a, b in out)
    return out


def sample(t, x, p):
    u = (1 + t * x) % p
    v = sum(((-1) ** i % M) * (t * x) ** i for i in range(4)) % p
    if not u or not v:
        return 0, 1
    return sum((1 if z == 0 else -2) * pow(t, z*z+3*z+4, p)
               * pow(u, z+2, p) * v*v for z in range(-1, 2)) % p, 0


def primes(m, bound):
    acc = 1
    for a in count(3):
        p = m * a + 1
        if all(p % b for b in range(2, 1 + isqrt(p))):
            yield p
            acc *= p
            if acc > bound:
                return


def solve(mat, rhs, modulus):
    # These matrices are invertible modulo p, including when modulus=p^2.
    a = [row + [value] for row, value in zip(mat, rhs)]
    for j in range(len(a)):
        k = next(i for i in range(j, len(a)) if a[i][j] % (3 if modulus == M else modulus))
        a[k], a[j] = a[j], a[k]
        inv = pow(a[j][j], -1, modulus)
        a[j] = [v * inv % modulus for v in a[j]]
        for i in range(len(a)):
            if i != j:
                a[i] = [(v - a[i][j] * w) % modulus for v, w in zip(a[i], a[j])]
    return [row[-1] for row in a]


def interpolate(xs, ys, p):
    return solve([[pow(x, i, p) for i in range(len(xs))] for x in xs], ys, p)


def centered(res, ps):
    product = prod(ps)
    c = sum(a * (product // p) * pow(product // p, -1, p) for a, p in zip(res, ps)) % product
    return c if c <= product // 2 else c - product


def reduced_x(poly):
    # Reduce at X^2+1 modulo 9.
    return [sum(c * (-1) ** (i // 2) for i, c in enumerate(poly) if i % 2 == b) % M
            for b in (0, 1)]


def remainder(cs, phi):
    work = list(cs)
    while len(work) >= len(phi):
        c = work[-1]
        for i, v in enumerate(reversed(phi)):
            work[-1-i] -= c * v
        work.pop()
    return work


def check_interpolation():
    target = direct()
    bound = 2 * sum(map(abs, target.values()))
    equations, rhs = [], [[], []]
    zeroes = 0
    for m in PERIODS:
        ps = list(primes(m, bound))
        tables = []
        for p in ps:
            ts = [t for t in range(1, p) if pow(t, m, p) == 1]
            assert len(ts) == m
            rows = []
            for x in XS:
                vals, hits = zip(*(sample(t, x, p) for t in ts))
                zeroes += sum(hits)
                rows.append(interpolate(ts, vals, p))
            tables.append([interpolate(XS, ys, p) for ys in zip(*rows)])
        folded = []
        for a in range(m):
            xs = [centered([t[a][b] for t in tables], ps) for b in range(len(XS))]
            assert xs == [sum(target[c, b] for c in range(a, N, m)) for b in range(len(XS))]
            folded.append(reduced_x(xs))
        for j in range(2):
            rhs[j].extend(remainder([v[j] for v in folded], PHI[m]))
        cols = [remainder([0] * a + [1] + [0] * (N-a-1), PHI[m]) for a in range(N)]
        equations.extend(list(row) for row in zip(*cols))
        print('period', m, 'primes', ps)
    assert zeroes
    recovered = [solve(equations, v, M) for v in rhs]
    expected = [reduced_x([target[a, b] for b in range(len(XS))]) for a in range(N)]
    assert list(zip(*recovered)) == list(map(tuple, expected))
    print('zero nodes', zeroes, 'reconstructed coefficients', N)


def check_extreme():
    checks = 0
    for a in range(2, 30, 2):
        b = a*a + 1
        for x in list(range(a//2 + 1)) + [b*t for t in range(-10, 11)]:
            lo = a*x//b
            dists = [(x-a*w)**2+w*w for w in [lo, lo+1]]
            assert dists[0] != dists[1]
            assert min(dists) == (x*x if abs(x) <= a//2 else x*x//b)
            checks += 1
    print('unique digit minima', checks)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check_interpolation()
    check_extreme()
    print('All checks passed')
