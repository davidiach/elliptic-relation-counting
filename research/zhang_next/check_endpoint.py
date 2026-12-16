"""Finite arithmetic checks for the mixed product count and Ford constants."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, prod

def factor(n):
    p, fs = 2, Counter()
    while p*p <= n:
        while n % p == 0:
            fs[p] += 1
            n //= p
        p += 1
    if n > 1:
        fs[n] += 1
    return fs

def check_count():
    seen = 0
    for N in (10, 17, 25):
        slots = Counter({1: 1})
        for j in range(1, 6):
            nxt = Counter()
            for m, number in slots.items():
                for x in range(N+1, 2*N+1):
                    nxt[m*x] += number
            slots = nxt
            assert sum(slots.values()) == N**j
            for m, number in slots.items():
                fs = factor(m)
                tau = prod(comb(j+b-1,b) for b in fs.values())
                upper = prod(p**b*Q(p,p-1)**j if p <= j else j**b
                             for p,b in fs.items())
                assert number <= tau <= upper
                seen += 1
    return seen

def check_mesh():
    for t in range(1, 2001):
        a = Q(t, 11)
        lo, hi = -(-t//11), 2*t//11
        total = sum(min(Q(i,4),i-a,a-Q(i,2)) for i in range(lo,hi+1))
        assert abs(total-a*a/6) <= 1

if __name__ == '__main__':
    print("Distinct products checked across bins and draw counts", check_count())
    check_mesh()
    print("Triangular sums checked for 2000 rational mesh parameters")
    assert (Q(1,6)-Q(24,1000))/(128*Q(51,100)**2) > Q(428,100000)
    assert Q(99,100)**3*36/(Q(13366,100)*Q(51,100)**2) > Q(9,10)
    for theta,C in [(Q(1,4),9),(Q(2,5),8)]:
        slack = (Q(84,10000)*theta)**2*C**7 - Q(438,100)**2
        assert slack > 0
        print("Integer fraction", theta, "constant", C, "squared slack", slack)
