"""Small-field arity controls. The arity and width are supplied, not the Stage I schedule."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, prod
import json
import numpy as np
from finalize_case import multiple


def cyclic(a, b):
    n = len(a)
    values = np.convolve(a, b)
    ans = values[:n].copy()
    ans[:-1] += values[n:]
    return ans


def corr(a, b):
    return cyclic(a, np.r_[b[0], b[:0:-1]])


def fixed_arity_seed(p, r, base, width, m, curve_a=0):
    coords = [multiple(i, base, p, curve_a) for i in range(1, r)]
    assert multiple(r, base, p, curve_a) is None and len(set(coords)) == r - 1
    words = np.array([(a, b) for a in range(1, p) for b in range(p)])
    mu = Fraction((r - 1) * width, p) ** m
    stats = []
    for parity in (0, 1):
        flags = np.zeros((len(words), r), np.int64)
        for g, (x, y) in enumerate(coords, 1):
            if y % 2 == parity:
                flags[:, g] = ((words[:, 0] * x + words[:, 1]) % p) < width
        pair = np.array([corr(row, row) for row in flags])
        stats.append((flags, pair))

    @lru_cache(None)
    def moment(domains):
        singles, pairs, denom = [], [], []
        for parity, ranges in enumerate(domains):
            valid = np.ones(len(words), bool)
            for i, (lo, hi) in enumerate(ranges):
                valid &= (lo <= words[:, i]) & (words[:, i] < hi)
            count = int(valid.sum())
            if not count:
                return None
            singles.append(stats[parity][0][valid].sum(axis=0).astype(object))
            pairs.append(stats[parity][1][valid].sum(axis=0).astype(object))
            denom.append(count)
        both = corr(singles[0], singles[1])
        h = (
            pairs[0] * denom[1]
            + pairs[1] * denom[0]
            + both
            + np.r_[both[0], both[:0:-1]]
        )
        return h, prod(denom)

    ranges = [[(1, p), (0, p), (1, p), (0, p)] for _ in range(m)]

    def potential():
        mass, second, den = 1, 1, 1
        conv = None
        for bounds in ranges:
            value = moment((tuple(bounds[:2]), tuple(bounds[2:])))
            if value is None:
                return None
            h, denominator = value
            mass *= h[0]
            second *= sum(h)
            den *= denominator
            conv = h if conv is None else cyclic(conv, h)
        return (
            Fraction(r * conv[0] + 64 * second, den) - 128 * mu * Fraction(mass, den)
        ) / mu**2 + 64

    for block in ranges:
        for slot in range(4):
            lo, hi = block[slot]
            lower_word = 0
            for bit in reversed(range(p.bit_length())):
                mid = lower_word + (1 << bit)
                if mid <= lo or mid >= hi:
                    if mid <= lo:
                        lower_word = mid
                    continue
                block[slot] = (lo, mid)
                left = potential()
                block[slot] = (mid, hi)
                right = potential()
                if left <= right:
                    hi = mid
                else:
                    lo = mid
                    lower_word = mid
                block[slot] = (lo, hi)
            assert hi == lo + 1
    seed = [[lo for lo, hi in bounds] for bounds in ranges]
    masks = []
    for pars in seed:
        items = []
        for g, (x, y) in enumerate(coords, 1):
            parity = y % 2
            address = (pars[2 * parity] * x + pars[2 * parity + 1]) % p
            if address < width:
                items.append((parity * width + address, g))
        masks.append([v for _, v in sorted(items)])
    return seed, masks, potential()


def screen(r, masks):
    # Earliest suffix completion at each total, stored in native address order.
    blocks = [[(x - b[0]) % r for x in b] for b in masks]
    m = len(blocks)
    suffix = {0: ()}
    tails = {}
    for i in reversed(range(m)):
        tails[i] = suffix
        for _ in range(2):
            new = {}
            for j, value in enumerate(blocks[i]):
                for total, path in suffix.items():
                    new.setdefault((value + total) % r, (j,) + path)
            suffix = new
    assert len(suffix) == r
    survivors = []
    for shift in range(1, r):
        forced = [suffix[shift]]
        for i, b in enumerate(blocks):
            for j, v in enumerate(b[1:], 1):
                tail = tails[i].get((shift - v) % r)
                if tail is not None:
                    forced.append((0,) * (2 * i + 1) + (j,) + tail)
        possible = []
        for i in range(m):
            counts = {int(row[2 * i] != 0) + int(row[2 * i + 1] != 0) for row in forced}
            if len(counts) == 1 and 0 not in counts:
                possible.append([i + 1, counts.pop()])
        if possible:
            survivors.append([shift, possible])
    holes = sorted(set(range(r)) - set(tails[0]))
    completions = [
        check_survivor(r, blocks, g, candidates) for g, candidates in survivors
    ]
    return dict(
        tail_holes=holes, surviving_first_use=survivors, completions=completions
    )


def check_survivor(r, blocks, shift, candidates):
    """Scan the genuine integer rows in native order, skipping rationally redundant subtrees."""
    m = len(blocks)
    offsets = np.cumsum([0] + [len(b) - 1 for b in blocks]).tolist()
    dim = offsets[-1]
    slots = [(i, sign) for sign in (-1, 1) for i in range(m) for _ in range(2)]
    choices = [
        [(sign * v, offsets[i] + j - 1 if j else -1) for j, v in enumerate(blocks[i])]
        for i, sign in slots
    ]
    support = [set() for _ in range(len(slots) + 1)]
    support[-1] = {0}
    for pos in reversed(range(len(slots))):
        support[pos] = {(w + v) % r for v, _ in choices[pos] for w in support[pos + 1]}
    basis = {}
    remaining = {tuple(c) for c in candidates}
    row = [0] * dim
    units = [False] * dim

    def reduce(vector):
        vector = list(vector)
        for col in sorted(basis):
            coeff = vector[col]
            if coeff:
                pivot = basis[col]
                d = gcd(coeff, pivot[col])
                vector = [
                    (pivot[col] // d) * x - (coeff // d) * y
                    for x, y in zip(vector, pivot)
                ]
                g = gcd(*vector)
                if g > 1:
                    vector = [v // g for v in vector]
        return vector

    def visit(pos, needed):
        nonlocal units, remaining
        if not remaining or len(basis) == dim or needed not in support[pos]:
            return
        if pos == len(slots):
            reduced = reduce(row)
            pivot = next((j for j, v in enumerate(reduced) if v), None)
            if pivot is not None:
                basis[pivot] = reduced
                remaining = {
                    (i, k)
                    for i, k in remaining
                    if sum(row[offsets[i - 1] : offsets[i]]) == k
                }
                units = [
                    fits or not any(reduce([int(i == j) for i in range(dim)]))
                    for j, fits in enumerate(units)
                ]
            return
        # All completions lie in this coordinate translate.
        if (
            pos >= 2 * m
            and all(units[offsets[slots[pos][0]] :])
            and not any(reduce(row))
        ):
            return
        _, sign = slots[pos]
        for v, col in choices[pos]:
            if col >= 0:
                row[col] += sign
            visit(pos + 1, (needed - v) % r)
            if col >= 0:
                row[col] -= sign
            if not remaining or len(basis) == dim:
                break

    visit(0, shift)
    assert not remaining or len(basis) == dim
    return dict(
        shift=shift,
        pivots_checked=len(basis),
        dimension=dim,
        surviving_counts=sorted(remaining),
    )


if __name__ == "__main__":
    output = []
    for m in (3, 4, 5, 6):
        q = next(x for x in range(1, 44) if x**m >= 16 * 43)
        width = (31 * q + 41) // 42
        seed, masks, phi = fixed_arity_seed(31, 43, (1, 2), width, m)
        output.append(
            dict(
                arity=m,
                width=width,
                curve="y^2=x^3+3 over F_31",
                order=43,
                seed=seed,
                masks=masks,
                phi=str(phi),
                **screen(43, masks),
            )
        )
    print(json.dumps(output, indent=2))
