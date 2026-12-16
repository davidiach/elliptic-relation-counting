"""Finite exact checks for the counting arguments in polynomial.md and sharp.md.

These are scaled combinatorial fixtures. They do not test an asymptotic
prime distribution estimate or implement an elliptic curve algorithm.
Run with Python 3.10 or later, without -O.
"""

from collections import Counter
from itertools import product
from math import factorial, isqrt, prod


def prime_prefix(n):
    flags = bytearray([1]) * (n + 1)
    flags[0:2] = bytes(2)
    for p in range(2, 1 + isqrt(n)):
        if flags[p]:
            flags[p * p :: p] = bytes(1 + (n - p * p) // p)
    prefix = [0]
    for b in flags:
        prefix.append(prefix[-1] + b)
    return prefix


def adjust(x, z):
    assert x * 100 <= z
    a = 2
    while 10 * a * x < 11 * z:
        a *= 2
    c = a if 10 * a * x <= 18 * z else a // 4 * 3
    assert 11 * z <= 10 * c * x <= 18 * z and c % 2 == 0
    return c


def sum_squares(events):
    # The number active is constant between consecutive endpoints.
    prev = total = active = 0
    for p, change in sorted(events.items()):
        total += active**2 * (p - prev)
        active += change
        prev = p
    assert active == 0
    return total


def check(z, primes, h):
    # Count ordered sequences exactly, without conditioning on distinctness.
    original = Counter(prod(t) for t in product(primes, repeat=h))
    assert sum(original.values()) == len(primes) ** h
    assert max(original.values()) <= factorial(h)
    adjusted = Counter()
    multipliers = set()
    for x, weight in original.items():
        c = adjust(x, z)
        multipliers.add(c)
        n = c * x
        assert n not in adjusted
        adjusted[n] = weight
        for small in (2, 3):
            while n % small == 0:
                n //= small
        assert n == x

    events = Counter()
    prime_events = Counter()
    width = isqrt(4 * z)
    prefix = prime_prefix(2 * z)
    incidences = 0
    for n, weight in adjusted.items():
        events[n - width] += weight
        events[n + width + 1] -= weight
        # The strict endpoint n+sqrt(n)-3 has last integer n+isqrt(n-1)-3.
        last = n + isqrt(n - 1) - 3
        assert n < last <= 2 * z
        incidences += weight * (prefix[last + 1] - prefix[n + 1])
        prime_events[n + 1] += weight
        prime_events[last + 1] -= weight
    energy = sum_squares(events)
    # A common multiplier and a common center imply |x-y| <= 4 min(x,y)/sqrt(z).
    close = sum(
        a * b
        for x, a in original.items()
        for y, b in original.items()
        if (x - y) ** 2 * z <= 16 * min(x, y) ** 2
    )
    assert energy <= len(multipliers) ** 2 * (2 * width + 1) * close
    active = prev = first = second = support = 0
    for p, change in sorted(prime_events.items()):
        count = prefix[p] - prefix[prev]
        first += active * count
        second += active**2 * count
        if active:
            support += count
        active += change
        prev = p
    assert active == 0 and first == incidences and second <= energy
    assert 0 < first**2 <= support * second
    print(z, h, len(original), len(multipliers), energy, first, support)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for x in range(1, 2001):
        for z in (100 * x, 107 * x + 1, 189 * x, 513 * x - 1):
            adjust(x, z)
    print("Adjustment checks passed on 8000 input pairs")
    print("Z h products multipliers energy incidences primes")
    check(222400, (7, 11, 13), 3)
    check(429000, (17, 19, 23, 29, 31), 2)
    check(1000000, (11, 13, 17, 19), 3)
    check(2900000, (7, 11, 13), 4)
    print("Finite product-mass, collision, incidence and Cauchy checks passed")
