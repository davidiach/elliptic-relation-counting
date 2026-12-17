"""Finite models for saddle-count.md. These do not test prime asymptotics."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, prod


def check_exponents():
    outer = Q(7, 12)
    loss = 1 - outer
    slots = Q(3, 8)
    floor = Q(85, 100)
    assert floor**2 > Q(7, 10)
    assert floor*loss == Q(17, 48) < slots < loss
    assert slots + 3*outer - 2 == 1 - 3*outer/2 == Q(1, 8)
    assert 3*loss == Q(5, 4) > Q(3, 2)-3*loss/2 == Q(7, 8)
    assert loss+3*outer-2 == Q(1, 6)
    assert -loss-2+3*loss == -Q(7, 6)
    assert Q(".999")**3 * floor**3 * 10**10/(Q("133.66")*Q(".7")**2) > 800
    assert Q(11, 5)**7 * Q(13, 2)**4 < Q("6.42")**7
    assert Q(5, 12) / Q(13, 2) == Q(5, 78)
    print("Both schedules and grouped-moment margins passed")


def check_crossings():
    """Exact first crossings for a three-valued increment law."""
    B, multiplicity = 20, {17: 1, 18: 2, 19: 3}
    width = sum(multiplicity.values())
    mean = Q(sum(x*w for x,w in multiplicity.items()), width)
    checks = 0
    for target_count in (400, 625, 900):
        for j in (20, 39):
            radius = 10*isqrt(target_count)
            left, right = target_count-j-radius, target_count-j+radius
            target = (target_count-j)*mean-1
            assert left*mean+8*B*isqrt(target_count) <= target
            assert right*mean-8*B*isqrt(target_count) >= target
            below, hits = Counter({0: 1}), Counter()
            denominator = 1
            for i in range(1, right+1):
                nxt = Counter()
                denominator *= width
                for pos, cnt in below.items():
                    for step, number in multiplicity.items():
                        new = pos+step
                        if new*target.denominator < target.numerator:
                            nxt[new] += number*cnt
                        else:
                            overshoot = new-target
                            assert 0 <= overshoot <= B
                            hits[i, int(overshoot)] += Q(number*cnt, denominator)
                below = nxt
                if not below:
                    break
            assert sum(hits.values()) + Q(sum(below.values()), denominator) == 1
            middle = [v for (i,_),v in hits.items() if left <= i <= right]
            assert sum(middle) >= Q(15, 16)
            assert max(middle)*(right-left+1)*(B+1) >= Q(15, 16)
            checks += 1
    print(checks, "finite first-crossing distributions")


def omega(d):
    count, p = 0, 2
    while d > 1:
        while d % p == 0:
            d //= p
            count += 1
        p += 1
    return count


def check_atoms():
    # The rational tilt sigma = 0 has weights proportional to 1/p.
    # This tests the exact finite assignment and cancellation inequalities.
    ps = (5, 7, 11)
    Z = sum(Q(1, p) for p in ps)
    M = 6
    integers = range(M+1, 2*M+1)
    seen = 0
    for h, j in ((2, 2), (3, 2), (3, 3), (4, 2)):
        probabilities, counts = Counter(), Counter()
        for row in product(*([ps]*h + [integers]*j)):
            P1, M1 = prod(row[:h]), prod(row[h:])
            n = P1 * M1
            weight = 1/(Z**h * P1 * M**j)
            assert weight*n <= 2**j / Z**h
            probabilities[n] += weight
            counts[n] += 1
        assert sum(probabilities.values()) == 1
        for n, count in counts.items():
            b = omega(n)-h
            upper = factorial(h+b)*j**b//factorial(b)
            assert count <= upper <= factorial(h)*(h+b)**b*j**b
            assert n*probabilities[n] <= upper*2**j/Z**h
        seen += len(counts)
    print(seen, "tilted product atoms and labeled assignment bounds")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O so assertions are checked.")
    check_exponents()
    check_crossings()
    check_atoms()
