"""Exact local checks of the radius and character-width arguments."""
from math import isqrt, gcd


def minimum(a, s):
    b = a*a + 1
    r = (a*s+b//2)//b
    u = s-a*r
    cost = u*u+r*r
    assert b*cost == s*s+(a*u-r)**2 and 2*abs(a*u-r) < b
    return cost


def four_squares(n):
    pairs = {i*i+j*j: (i,j) for i in range(isqrt(n)+1)
             for j in range(isqrt(n-i*i)+1)}
    for t, ij in pairs.items():
        if n-t in pairs:
            return ij+pairs[n-t]
    raise ArithmeticError("No four-square representation")


def check(a, R, phi):
    b = a*a+1
    assert 4*b*R < (b*phi)**2
    rhs = b*(a*a-4*a)-4
    assert rhs > 0 and 64*b*R < rhs**2
    s = isqrt(b*R)
    while minimum(a,s) > R:
        s -= 1
    assert minimum(a,s+1) > R
    delta = R-minimum(a,s)
    assert b*delta < 2*s+a*b+1
    assert 4*delta < a*a
    t = four_squares(delta)
    assert all(minimum(a,x) == x*x for x in t)
    assert sum(minimum(a,x) for x in (s,)+t) == R
    assert 4*b*delta < b*b


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O so assertions are checked.")
    small = 0
    for a in range(2, 22, 2):
        b = a*a+1
        table = {}
        for u in range(-50,51):
            for r in range(-50,51):
                s, cost = u+a*r, u*u+r*r
                table[s] = min(table.get(s,cost),cost)
        for s in range(-100,101):
            assert table[s] == minimum(a,s)
            assert b*(minimum(a,s+1)-minimum(a,s)) <= 2*s+a*b+1
            small += 1
    count = 0
    for a in (40, 42, 48, 64, 86, 100, 128, 160, 200):
        b = a*a+1
        phi = sum(gcd(i,b) == 1 for i in range(b))
        cap = 10*(4*b)**2//12
        for R in [cap*i//97 for i in range(98)]:
            check(a,R,phi)
            count += 1
    print(small, "brute-force minima and increment bounds passed")
    print(count, "five-coordinate witnesses and width bounds passed")


if __name__ == "__main__":
    main()
