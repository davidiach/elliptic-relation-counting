"""Tiny exact models for small-characteristic-reserve.md. No elliptic curves."""

from fractions import Fraction
from itertools import product
from math import gcd


def add(u, v, moduli):
    return tuple((a + b) % m for a, b, m in zip(u, v, moduli))


def scale(a, v, moduli):
    return tuple(a * b % m for b, m in zip(v, moduli))


def apply(columns, vector, moduli):
    assert len(columns) == len(vector)
    result = (0,) * len(moduli)
    for c, v in zip(columns, vector):
        result = add(result, scale(v, c, moduli), moduli)
    return result


def squared(v):
    return sum(x * x for x in v)


def witness(columns, radius, moduli):
    candidates = product(range(-radius, radius + 1), repeat=len(columns))
    return next(
        (
            v
            for v in candidates
            if 0 < squared(v) <= radius**2
            and not any(apply(columns, v, moduli))
        ),
        None,
    )


def digits(value, weights, base, radius):
    xs = [0] * len(weights)
    for j in reversed(range(len(weights))):
        xs[j], value = divmod(value, weights[j])
    assert squared([value] + xs) <= (len(weights) + 1) * (base * radius) ** 2
    return value, xs


def check_tables():
    complete = partial = noncoprime = values = 0
    base, radius, s = 3, 2, 3
    for moduli in ((8,), (13,), (22,), (4, 5), (3, 9)):
        group = list(product(*(range(m) for m in moduli)))
        for start in group:
            if witness([start], radius, moduli):
                continue
            for point in group:
                records = []
                columns = [start]
                for j in range(s):
                    place = scale(base**j, point, moduli)
                    relation = witness(columns + [place], radius, moduli)
                    if relation is None:
                        columns.append(place)
                        for _, vector in records:
                            vector.append(0)
                        a, v = 1, [0] * (len(columns) - 1) + [1]
                    else:
                        b = relation[-1]
                        assert b
                        a = abs(b)
                        v = [-x if b > 0 else x for x in relation[:-1]]
                    records.append((a, v))
                    assert 1 <= a <= radius and squared(v) <= radius**2
                    assert apply(columns, v, moduli) == scale(a, place, moduli)
                    assert witness(columns, radius, moduli) is None
                    if len(columns) == s:
                        complete += 1
                        break
                else:
                    partial += 1
                    order = next(
                        i for i in range(1, len(group) + 1)
                        if not any(scale(i, point, moduli))
                    )
                    noncoprime += any(gcd(a, order) > 1 for a, _ in records)
                    weights = [a * base**j for j, (a, _) in enumerate(records)]
                    for value in range(base**s):
                        u, xs = digits(value, weights, base, radius)
                        z = [
                            sum(x * v[k] for x, (_, v) in zip(xs, records))
                            for k in range(len(columns))
                        ]
                        assert u + sum(x * w for x, w in zip(xs, weights)) == value
                        realized = add(scale(u, point, moduli), apply(columns, z, moduli), moduli)
                        assert realized == scale(value, point, moduli)
                        values += 1
    assert min(complete, partial, noncoprime, values) > 0
    print(f"Full tables {complete}, partial {partial}, noncoprime {noncoprime}, values {values}")


def check_unordered_weights():
    # The source proof permits a_j > B, so the weights need not increase.
    base, radius, s = 2, 5, 4
    count = 0
    for factors in product(range(1, radius + 1), repeat=s):
        weights = [a * base**j for j, a in enumerate(factors)]
        if weights == sorted(weights):
            continue
        for value in range(base**s):
            u, xs = digits(value, weights, base, radius)
            assert u + sum(x * w for x, w in zip(xs, weights)) == value
            count += 1
    assert count
    print(f"Out-of-order expansions {count}")


def check_moment():
    # Enumerate equally likely outcomes with values 0 or c_i.
    cs = (2, 3, 4, 5)
    outcomes = [
        tuple(c if i == 0 else 0 for i, c in zip(indices, cs))
        for indices in product(*(range(c) for c in cs))
    ]
    n = len(outcomes)
    for r in (1, 2, 3):
        exact = Fraction(sum((sum(row) - len(cs)) ** (2 * r) for row in outcomes), n)
        reduced = 0
        for word in product(range(len(cs)), repeat=2 * r):
            term = 1
            for i, c in enumerate(cs):
                degree = word.count(i)
                term *= Fraction((c - 1) ** degree + (c - 1) * (-1) ** degree, c)
            if any(word.count(i) == 1 for i in range(len(cs))):
                assert term == 0
            else:
                assert len(set(word)) <= r
                reduced += term
        assert exact == reduced
        misses = Fraction(sum(not any(row) for row in outcomes), n)
        assert misses <= exact / len(cs) ** (2 * r)
    print("Centered moments of orders 2, 4, 6 verified")


if __name__ == "__main__":
    check_tables()
    check_unordered_weights()
    check_moment()
