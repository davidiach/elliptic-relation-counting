"""Exact parameter and finite model tests for spread-auxiliary.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def check_constants():
    # The first 15 terms are a rational lower bound on exp(7/2).
    partial = sum(Q(7, 2)**i / factorial(i) for i in range(15))
    assert Q(3, 8) / partial < Q(".0114")
    for D, theta, tau, R, g, b, delta, gram_min, measure_max, suppress in (
        tuple(map(Q, ("3", "2/5", ".51", "2.3", ".146", ".0042",
                      ".012", ".151", ".029", ".03024"))),
        tuple(map(Q, ("11/5", "1", ".501", "2.2", ".143", ".00446",
                      ".0114", ".1438", ".043", ".0431728"))),
    ):
        gram = Q(".999")**3 * R**2 / (Q("133.66")*tau**2)
        assert gram > gram_min > Q(".1435") > Q(1, 7)
        assert g > Q(1, 7)
        near = (Q(1, 6)-2*delta)/(128*tau**2)
        assert near > b
        if D == Q(11, 5):
            assert near > Q(".00447")
        assert 1000 - 1999*tau < -1
        assert Q(".999")**3 * 1000**2 / (Q("133.66")*tau**2) > 10
        measure_sq = (g*R)**2 * Q(7, 12)**3 / D**3
        assert measure_sq < measure_max**2
        assert measure_max < suppress == 2*b*theta*D**2
        print("D =", D, "squared large-set cost", measure_sq,
              "squared suppression", suppress**2)
    assert 2*Q(7, 12) - 1 == Q(1, 6) > Q(1, 8) > Q(1, 12)
    assert 2*Q(5, 12) - 1 == -Q(1, 6)


def check_projection():
    # A finite-field version of the exact root-of-unity projector.
    seen = 0
    for m, a in [(1, 1), (1, 2), (1, 3), (2, 5), (3, 4), (2, 2)]:
        modulus = 2*a*m+1
        # Each chosen prime gives a multiplicative group containing all Q-th roots.
        p = {9: 433, 25: 101}.get(modulus, 421)
        assert (p-1) % modulus == 0
        w = next(w for w in range(2, p) if pow(w, modulus, p) == 1
                 and all(pow(w, k, p) != 1 for k in range(1, modulus)))
        bins = range(-m, m+1)
        tuples = [ix for ix in product(bins, repeat=a) if sum(ix) == 0]
        assert len(tuples)*modulus >= (2*m+1)**a
        for t in (1, 5, 7, 15, 31):
            value = {s: (t+s)**2+7*s for s in bins}
            direct = sum(prod(value[s] for s in ix) for ix in tuples)
            projected = sum(pow(sum(value[s]*pow(w, u*s, p)
                                    for s in bins), a, p)
                            for u in range(modulus))
            assert (modulus*direct - projected) % p == 0
            seen += 1
    print(seen, "exact zero-label Fourier projections")


def check_grouped_mass():
    bins = {-1: (3, 5), 0: (11, 13, 17), 1: (23, 29, 31, 37)}
    prime = {q: s for s in bins for q in bins[s]}
    mass = {q: Q(1, len(bins)*len(bins[s])) for q,s in prime.items()}
    c = max(q*mass[q] for q in prime)
    seen = 0
    for r in range(1, 6):
        groups = {}
        for row in product(prime, repeat=r):
            s = sum(prime[q] for q in row)
            n = prod(row)
            groups.setdefault(s, Counter())[n] += prod(mass[q] for q in row)
        assert sum(sum(row.values()) for row in groups.values()) == 1
        for row in groups.values():
            assert all(n*prob <= factorial(r)*c**r for n, prob in row.items())
            assert sum(v*v for v in row.values()) <= max(row.values())
            seen += len(row)
    print(seen, "product atoms with fixed sums of bin labels")


def omega(d):
    count, p = 0, 2
    while d > 1:
        while d % p == 0:
            d //= p
            count += 1
        p += 1
    return count


def check_restrictions():
    seen = 0
    for M, limit, forbidden in [(8, 2, 7), (15, 3, 5), (31, 3, 11)]:
        intervals = list(range(M+1, 2*M+1))
        allowed = [x for x in intervals if omega(x) <= limit and x % forbidden]
        tv = 1-Q(len(allowed), M)
        assert 0 < tv < 1
        for j in range(1, 5):
            old, new = Counter({1: 1}), Counter({1: 1})
            for _ in range(j):
                for values, slots in ((intervals, old), (allowed, new)):
                    updated = Counter()
                    for n, count in slots.items():
                        for x in values:
                            updated[n*x] += count
                    slots.clear()
                    slots.update(updated)
            assert all(count <= j**(j*limit) for count in new.values())
            dist = sum(abs(Q(old[n], M**j)-Q(new[n], len(allowed)**j)) for n in old)
            assert dist <= 2*(1-(1-tv)**j) <= 2*j*tv
            seen += len(new)
    print(seen, "restricted product atoms and exact variation bounds")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O so assertions are checked.")
    check_constants()
    check_projection()
    check_grouped_mass()
    check_restrictions()
