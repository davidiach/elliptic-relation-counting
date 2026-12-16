"""Finite tests of the determinant span and exceptional-column count.

Uses only the Python standard library. The point checks run over smooth curves
over F5 and F7. The linear-algebra test uses the distinct nodal branches
themselves, so it checks spanning modulo S.
"""
from itertools import combinations, product
from math import prod


def nodal(p):
    for u in range(2, p - 1):
        a = pow(1 - u, -1, p)
        yield u * a**2 % p, u**2 * a**3 % p


def det(rows, p):
    a = [list(row) for row in rows]
    n = len(a)
    out = 1
    for i in range(n):
        k = next((k for k in range(i, n) if a[k][i] % p), None)
        if k is None:
            return 0
        if k != i:
            a[i], a[k] = a[k], a[i]
            out = -out
        out = out * a[i][i] % p
        w = pow(a[i][i], -1, p)
        for k in range(i+1, n):
            c = w * a[k][i] % p
            a[k] = [(x-c*y) % p for x, y in zip(a[k], a[i])]
    return out


def span(p, s):
    points = list(dict(nodal(p)).items())[:s]
    assert len(points) == s
    basis = {}
    for j in range(1, (s-1)//2+1):
        for subset in combinations(range(s), j):
            other = [i for i in range(s) if i not in subset][:j+1]
            indices = list(subset) + other
            table = {}
            for signs in product([1, -1], repeat=2*j+1):
                rows = []
                for i, t in zip(indices, signs):
                    x, y = points[i]
                    if t == -1:
                        y = -x-y
                    rows.append([x**l % p for l in range(j+1)] +
                                [y*x**l % p for l in range(j)])
                table[signs] = det(rows, p)
            # Rows of a signed ordinary determinant are unit rescalings
            # of net evaluations. Compare the alternating sum at each branch.
            def vand(ids):
                return prod(points[b][0]-points[a][0] for a, b in combinations(ids, 2))

            factor = (-1)**(j*(j+1))*2**(j+1)*vand(subset)*vand(other)
            assert factor % p
            values = []
            for eps in product([1, -1], repeat=s):
                z = sum(prod(t[:j])*table[tuple(eps[i]*h for i,h in zip(indices, t))]
                        for t in table) % p
                expected = prod(eps[i]*(points[i][0]+2*points[i][1]) for i in subset)
                assert z == factor*expected % p
                values.append(z)
            basis[subset] = values
    # Multiply up to three signed combinations and check actual rank.
    rows = []
    m = (s-1)//2
    for j in range(s+1):
        for subset in combinations(range(s), j):
            factors = [basis[subset[b:b+m]] for b in range(0, j, m)]
            assert len(factors) <= 3
            rows.append([prod(f[l] for f in factors) % p for l in range(2**s)])
    assert det(rows, p)
    print(f"F{p}, s={s}, span rank {2**s}")


def smooth(coeffs, p):
    a,b,c,d,e = coeffs
    b2, b4, b6 = a*a+4*b, 2*d+a*c, c*c+4*e
    b8 = a*a*e + 4*b*e - a*c*d + b*c*c - d*d
    return (-b2*b2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6) % p


def exceptions(p):
    count = hits = worst = 0
    nodes = list(nodal(p))
    for coeffs in product(range(p), repeat=5):
        if not smooth(coeffs, p):
            continue
        count += 1
        a,b,c,d,e = coeffs
        E = set()
        for xi, y in nodes:
            for beta in range(p):
                # Test the original polynomial by direct evaluation.
                def residual(t):
                    x = xi+beta*t
                    lhs = y*y + ((1+(a-1)*t)*x+c*t)*y
                    rhs = x**3 + t*(b*x*x+d*x+1) + (e-1)*t*t
                    return (lhs-rhs) % p

                if all(residual(t) == 0 for t in range(4)):
                    assert beta*(beta+b) % p == 0
                    if beta == 0:
                        assert e == 1
                    else:
                        assert ((a-1)*beta*y-beta**2*xi-d*beta+1-e) % p == 0
                    E.add((xi, y, beta))
        assert len({x for x,y,t in E if t == 0}) <= (5 if e == 1 else 0)
        assert len({x for x,y,t in E if t != 0}) <= (2 if b != 0 else 0)
        hits += len(E)
        worst = max(worst, len(E))
    print(f"F{p}, {count} smooth models, {hits} exceptional triples, max {worst}")


def seven_exceptions():
    p = 23
    a,b,c,d,e = 4,7,11,9,1
    assert smooth((a,b,c,d,e),p) == 16
    triples = [(3,19,-7), (12,13,0), (10,12,0), (6,12,-7),
               (7,12,0), (18,19,0), (2,19,0)]
    xs, params = set(), set()
    for xi, y, beta in triples:
        u = y * pow(xi+y, -1, p) % p
        assert xi == u*pow(1-u, -2, p) % p
        assert y == u*u*pow(1-u, -3, p) % p
        assert (2*y+a*(xi+beta)+c) % p != 0
        xs.add((xi+beta) % p)
        params.update({u, pow(u,-1,p)})
        for t in range(p):
            x = xi+beta*t
            assert (y*y+((1+(a-1)*t)*x+c*t)*y-x**3-b*t*x*x-d*t*x-t-(e-1)*t*t) % p == 0
    assert len(xs) == 7 and len(params) == 14
    print("F23, seven distinct exceptional columns verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    for prime, size in [(13, 5), (17, 6), (19, 7)]:
        span(prime, size)
    for prime in (5, 7):
        exceptions(prime)
    seven_exceptions()
