"""Exact finite tests for the bookkeeping in sharp-third.md, not the analytic estimates."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import prod, isqrt

cases = 0
for m, h in ((1, 2), (1, 4), (2, 3), (3, 4), (4, 5)):
    bins = range(-m, m + 1)
    counts = Counter(map(sum, product(bins, repeat=h)))
    assert all(counts[i] == counts[-i] and counts[i] >= counts[i+1]
               for i in range(h*m+1))
    assert counts[0] * (2*h*m+1) >= (2*m+1)**h
    labels = [ix for ix in product(bins, repeat=h) if sum(ix) == 0]
    for v in (2, 5, 11, 13):
        # Conditional expectation of products of exact rational complex numbers.
        def mul(x, y):
            return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])
        def norm(z):
            return z[0]**2+z[1]**2
        a = {i: (Q(i, 2*m+1), Q((i*i+1) % v, 2*v)) for i in bins}
        total = [0, 0]
        for ix in labels:
            z = (1, 0)
            for i in ix:
                z = mul(z, a[i])
            total[0] += z[0]
            total[1] += z[1]
        assert norm(total) <= len(labels)**2 * max(map(norm, a.values()))**h
        cases += 1
print(cases, "conditional transform checks")

# Unequal bin sizes, exact atom masses and the independent deletion comparison.
groups = {-1: (3, 5), 0: (11, 13, 17), 1: (23, 29, 31, 37)}
h = 3
labels = [ix for ix in product(groups, repeat=h) if sum(ix) == 0]
mass, count = Counter(), Counter()
loss = Q()
for ix in labels:
    for row in product(*(groups[i] for i in ix), range(7, 11), range(7, 11)):
        p = Q(1, len(labels)*16*prod(len(groups[i]) for i in ix))
        if 11 in row:
            loss += p
            continue
        atom = 2*prod(row)
        mass[atom] += p
        count[atom] += 1
        raw = Q(1, 3**h*16*prod(len(groups[i]) for i in ix))
        assert p <= raw*(2*h+1)
assert sum(mass.values()) + loss == 1
assert all(mass[x] <= Q(count[x], len(labels)*16*2**3) for x in count)
print(len(mass), "retained product atoms. Deleted mass", loss)

# Rational majorants for the actual log segment. e^(eta/4) <= 1+eta/2.
for t in (64, 128, 256, 512):
    X = t*t
    for degree in (1, 2):
        centers = range(X, 2*X+1) if degree == 1 else [i*i for i in range(t, isqrt(2*X)+1)]
        last = 0
        for a in centers:
            assert Q(a, 64*t) > 1 or t == 64
            assert Q(18*a, 4*64*t)**2 < Q(a, 4)
            end = a+Q(a, 128*t)
            if degree == 2:
                assert a > last
            else:
                assert end-a <= Q(t, 64)
            last = end
print("integer and square center overlap inequalities passed")
