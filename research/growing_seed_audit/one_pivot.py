"""Reproduce the deficit-one census and the scalar interval checks."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate
from math import gcd, prod
from pathlib import Path

import numpy as np
from flint import fmpz_mat, nmod_mat

from joint_hole_rank import completed, trial


# (field, curve a, curve b, arity) of the scaled inputs used in the census.
CASES = (
    (13, 0, 11, 5),
    (17, 3, 12, 3),
    (17, 5, 7, 3),
    (17, 16, 5, 7),
    (23, 4, 14, 3),
    (23, 7, 19, 6),
    (23, 14, 2, 3),
    (23, 15, 6, 3),
    (23, 16, 20, 3),
    (23, 17, 11, 3),
    (23, 17, 12, 4),
    (23, 18, 22, 3),
    (23, 19, 4, 3),
    (23, 20, 1, 4),
    (23, 21, 15, 3),
    (23, 22, 4, 3),
    (29, 4, 1, 6),
    (29, 4, 28, 3),
    (29, 5, 22, 3),
    (29, 5, 25, 5),
    (29, 6, 6, 4),
    (29, 6, 6, 6),
    (29, 6, 23, 5),
    (29, 6, 23, 6),
    (29, 7, 27, 6),
    (29, 8, 23, 6),
    (29, 9, 7, 3),
    (29, 12, 22, 6),
    (29, 16, 8, 6),
    (29, 16, 8, 7),
    (29, 20, 2, 3),
    (29, 22, 16, 6),
    (29, 24, 3, 7),
    (29, 25, 17, 6),
    (29, 27, 20, 3),
    (29, 27, 20, 4),
    (29, 28, 16, 3),
    (29, 28, 16, 6),
    (29, 28, 28, 5),
    (31, 14, 30, 5),
    (31, 25, 23, 5),
    (37, 0, 24, 7),
    (61, 0, 6, 6),
    (67, 0, 12, 4),
    (73, 0, 44, 7),
)


def minimum_width(blocks, r):
    """Minimize the sum of shortest containing circular arc widths."""
    best = (len(blocks) * r, 0)
    for lo in range(1, r // 2 + 1, 16384):
        scales = np.arange(lo, min(lo + 16384, r // 2 + 1), dtype=np.int64)
        total = np.zeros_like(scales)
        for b in blocks:
            assert (r - 1) ** 2 < 2**63 and len(b) > 0
            x = np.sort(scales[:, None] * np.asarray(b) % r, axis=1)
            gap = x[:, 0] + r - x[:, -1]
            if len(b) > 1:
                gap = np.maximum(gap, np.diff(x, axis=1).max(axis=1))
            total += r - gap
        i = total.argmin()
        best = min(best, (int(total[i]), int(scales[i])))
    return best


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def decode(key, blocks, offsets):
    row = [0] * offsets[-1]
    for sign in (1, -1):
        for i in reversed(range(len(blocks))):
            for _ in range(2):
                key, label = divmod(key, len(blocks[i]))
                if label:
                    row[offsets[i] + label - 1] += sign
    assert key == 0
    return row


def first_nonzero(blocks, offsets, r, shift, normal):
    """Find the earliest valid signed key whose normal evaluation is nonzero."""
    slots = []
    for sign in (-1, 1):
        for i, block in enumerate(blocks):
            scores = [0] + normal[offsets[i] : offsets[i + 1]]
            options = [(sign * a, sign * s) for a, s in zip(block, scores)]
            slots.extend([options, options])
    suffixes = [{} for _ in range(len(slots) + 1)]
    suffixes[-1][0] = (0, 0)
    for i in reversed(range(len(slots))):
        bounds = suffixes[i]
        for a, score in slots[i]:
            for value, (low, high) in suffixes[i + 1].items():
                dest = (a + value) % r
                low, high = score + low, score + high
                if dest in bounds:
                    old_low, old_high = bounds[dest]
                    low, high = min(low, old_low), max(high, old_high)
                bounds[dest] = low, high
    key, total, evaluation = 0, 0, 0
    for i, options in enumerate(slots):
        for ordinal, (a, score) in enumerate(options):
            bounds = suffixes[i + 1].get((shift - total - a) % r)
            if bounds is not None and bounds != (-(evaluation + score),) * 2:
                total += a
                evaluation += score
                key = key * len(options) + ordinal
                break
        else:
            raise AssertionError("no nonzero completion")
    assert total % r == shift and evaluation
    return key, evaluation


def check_hole(case, blocks, shift, has_arc):
    t, r = case["slots"], case["r"]
    j = len(blocks) - (t + 1) // 2
    k = 1 if t % 2 else 2
    offsets = list(accumulate((len(b) - 1 for b in blocks), initial=0))
    start = offsets[j]
    limit = len(blocks[j]) ** k * prod(len(b) ** 2 for b in blocks[j + 1 :])
    result = completed(blocks, r, shift)
    keys = result["selected_keys"]
    rows = [decode(key, blocks, offsets) for key in keys]
    core = [row[start:] for key, row in zip(keys, rows) if key < limit]
    assert len(core) == offsets[-1] - start - 1
    kernel, dim = fmpz_mat(core).nullspace()
    assert dim == 1
    u = [int(kernel[i, 0]) for i in range(len(core) + 1)]
    divisor = gcd(*u)
    u = [0] * start + [v // divisor for v in u]
    z = [int(start <= col < offsets[j + 1]) for col in range(offsets[-1])]
    mandatory = {}
    for col in reversed(range(start)):
        index = next(i for i, row in enumerate(rows) if row[col])
        row = rows[index]
        assert row[col] == 1 and not any(row[:col])
        mandatory[index] = col
        u[col] = -dot(row, u)
        z[col] = k - dot(row, z)
    assert len(mandatory) == start
    (idx,) = (i for i, key in enumerate(keys) if key >= limit and i not in mandatory)
    w = rows[idx]
    assert all(
        dot(row, u) == 0 and dot(row, z) == k for i, row in enumerate(rows) if i != idx
    )
    labels = [v for b in blocks for v in b[1:]]
    assert all(dot(row, labels) % r == shift for row in rows)
    s = [k * x - shift * a for x, a in zip(labels, z)]
    beta, delta = dot(w, u), k - dot(w, z)
    assert beta and dot(w, s) % r == shift * delta % r
    out = [beta * a - shift * delta * b for a, b in zip(s, u)]
    assert all(dot(v, out) % r == 0 for v in rows)
    assert first_nonzero(blocks, offsets, r, shift, u) == (keys[idx], beta)
    det = int(fmpz_mat(rows).det())
    assert det == result["basis_determinant"] and det % beta == 0
    rank_loss = len(core) - nmod_mat(core, r).rank()
    assert (det % r == 0) == (rank_loss > 0 or beta % r == 0)
    if rank_loss == 0:
        assert (Fraction(result["eta"]) == 1) == (delta % r != 0)
    if t % 2:
        S = {0}
        for b in blocks[j + 1 :]:
            for _ in range(2):
                S = {(x + y) % r for x in S for y in b}
        conflict = any(
            (shift - a - b) % r in S for a in blocks[j][1:] for b in blocks[j][1:]
        )
        if rank_loss == 0 and conflict:
            assert (
                keys[idx] < limit * len(blocks[j])
                and delta == -1
                and result["eta"] == "1"
            )
    return ("odd" if t % 2 else "even", rank_loss, has_arc, result["eta"] == "1"), (
        beta,
        delta,
        result["eta"],
        keys[idx],
    )


def main():
    counts = Counter()
    for p, a, b, m in CASES:
        case = trial(p, b, m, a)
        assert case and Fraction(case["phi"]) <= Fraction(373, 336)
        r, t = case["r"], case["slots"]
        blocks = [[(x - B[0]) % r for x in B] for B in case["masks"]]
        j = m - (t + 1) // 2
        width, _ = minimum_width(blocks[j + 1 :], r)
        for hole in case["holes"]:
            if hole["deficit"] == 1:
                group, details = check_hole(case, blocks, hole["shift"], 2 * width < r)
                counts[group] += 1
                if (p, a, b, m) in ((73, 0, 44, 7), (23, 17, 12, 4), (23, 17, 11, 3)):
                    print((p, a, b, m), hole["shift"], details)
    print("parity, native modular rank loss, short arc, eta=1")
    for group, n in sorted(counts.items()):
        print(group, n)
    assert counts == {
        ("odd", 0, True, True): 22,
        ("odd", 0, False, True): 19,
        ("odd", 1, False, False): 2,
        ("even", 0, True, True): 13,
        ("even", 0, True, False): 1,
    }
    for order, expected in ((4194403, 2371285), (5000011, 2717738)):
        fn = Path(__file__).parent / f"case_{order}" / "masks.txt"
        with fn.open() as f:
            r, _, size = map(int, f.readline().split())
            f.readline()
            tail = list(map(int, f.readline().split()))
        assert r == order and len(tail) == size
        width, scale = minimum_width([tail[:32]], r)
        print(f"order {r}: 32-label minimum width {width}, scale {scale}")
        assert width == expected and 2 * width > r


if __name__ == "__main__":
    main()
