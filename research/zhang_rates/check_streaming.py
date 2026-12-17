"""Exact finite tests for the lifted scalar functional. Standard Python 3."""
from math import prod
from random import Random


def evaluate(a, x, m):
    acc = 0
    for v in reversed(a):
        acc = (v + acc * x) % m
    return acc


def mul(a, b, m, cap=None):
    length = len(a) + len(b) - 1
    out = [0] * (length if cap is None else min(length, cap))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < len(out):
                out[i + j] = (out[i + j] + x * y) % m
    return out


def functional(a, w, tau, m):
    cap = len(w)
    assert tau[0] == 0
    poly = [0] * cap
    for v in reversed(a[:cap]):
        poly = mul(poly, tau, m, cap)
        poly[0] = (poly[0] + v) % m
    return sum(mul(poly, w, m, cap)) % m


def basis(nodes, index, m):
    out = [1]
    for j, z in enumerate(nodes):
        if j != index:
            out = mul(out, [-z, 1], m)
    d = evaluate(out, nodes[index], m)
    return [v * pow(d, -1, m) % m for v in out]


def fixed_weights(r, degree, k, m):
    """Fixed coefficient of all geometric Lagrange basis polynomials."""
    h = 1
    for i in range(1, k + 1):
        h = (-h * pow(r, 1-i, m) * (1-pow(r, i-2-degree, m)) *
             pow(1-pow(r, -i, m), -1, m)) % m
    d = prod(1-pow(r, -i, m) for i in range(1, degree+1)) % m
    b = pow(r, -degree-1, m)
    prev = 0
    for j in range(degree+1):
        z = pow(r, j, m)
        prev = (((1-z)*prev - (b-pow(r, -k, m))*h*pow(z, k+1, m)) *
                pow(1-b*z, -1, m)) % m
        yield prev * pow(z, -k, m) * pow(d, -1, m) % m
        if j < degree:
            d = d * (1-pow(r, j+1, m)) * pow(1-pow(r, j-degree, m), -1, m) % m


def binomial(a, b, p, e, count):
    m = p**(e+1)
    unit, valuation = 1, 0
    assert b % p
    yield 1
    for j in range(1, count):
        x, y = a-(j-1)*b, b*j
        if x == 0:
            yield from [0]*(count-j)
            return
        while x % p == 0:
            x //= p
            valuation += 1
        while y % p == 0:
            y //= p
            valuation -= 1
        assert valuation >= 0
        unit = unit*x*pow(y, -1, m) % m
        yield unit * pow(p, valuation, m) % m


def check():
    rng = Random(20261216)
    cases = failed_nodes = bin_tests = 0
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        for e in (0, 1, 2, 3):
            m = p**(e+1)
            for a in (-111, -3, 0, 4, p**(e+1), 81):
                for b in (1, 4) if p != 2 else (1,):
                    s = list(binomial(a, b, p, e, 75))
                    for i, x in enumerate(s):
                        num = prod(a-j*b for j in range(i))
                        den = prod(b*j for j in range(1, i+1))
                        while den % p == 0:
                            assert num % p == 0
                            num //= p
                            den //= p
                        assert x == num*pow(den, -1, m) % m
                    inv = list(binomial(-a, b, p, e, 75))
                    assert mul(s, inv, m, 75) == [1]+[0]*74
                    bin_tests += 1
            if p < 7:
                continue
            r = next(i for i in range(2, p)
                     if len({pow(i, j, p) for j in range(p-1)}) == p-1)
            for degree in range(3, min(p-3, 10)+1):
                nodes = [pow(r, j, m) for j in range(degree+1)]
                bases = [basis(nodes, i, m) for i in range(degree+1)]
                for k in range(degree+1):
                    assert list(fixed_weights(r, degree, k, m)) == [a[k] for a in bases]
                for _ in range(15):
                    k = rng.randrange(1, degree)
                    low = [rng.randrange(m) for _ in range(k+1)]
                    w = [rng.randrange(m) for _ in range(k+1)]
                    tau = [0] + [rng.randrange(m) for _ in range(k)]
                    d = rng.randrange(1, p)
                    poly = [p**e*d*x % m for x in low]
                    poly.extend(rng.randrange(m) for _ in range(degree-k))
                    vals = [evaluate(poly, x, m) for x in nodes]
                    acc = sum(v*functional(b, w, tau, m) for v,b in zip(vals,bases)) % m
                    assert acc == (p**e*d*functional(low, w, tau, m)) % m
                    assert acc % (p**e) == 0
                    assert (acc//(p**e))*pow(d,-1,p) % p == functional(low,w,tau,p)
                    failed_nodes += int(any(v % (p**e) for v in vals))
                    cases += 1
    assert failed_nodes > 0
    print(bin_tests, "prime-power binomial and reciprocal tests passed")
    print(cases, "dense-versus-streamed tests passed, including", failed_nodes,
          "with at least one indivisible node value")
    print("Geometric weight recurrences checked at all coefficients of each test grid")


if __name__ == "__main__":
    check()
