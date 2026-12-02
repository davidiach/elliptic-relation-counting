"""Compare every optimized seed decision to brute force over all 42^4 valid seed completions.

The tiny parameters test the moment arithmetic, independent of the large-input floor.
Pass a scratch folder containing the compiled and replayed p=7, r=13, T=3 fixture.
"""

from collections import Counter
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
from finalize_case import multiple


def verify(path):
    p, r, t = 7, 13, 3
    pts = [multiple(g, (1, 2), p) for g in range(1, r)]
    assert len(set(pts)) == r - 1
    words = list(product(range(1, p), range(p), range(1, p), range(p)))
    mask = [
        tuple(
            i
            for i, (x, y) in enumerate(pts, 1)
            if (w[2 * (y % 2)] * x + w[2 * (y % 2) + 1]) % p < t
        )
        for w in words
    ]
    distinct = sorted(set(mask))
    lookup = {v: i for i, v in enumerate(distinct)}
    scores = np.empty((len(distinct), len(distinct)), np.int64)
    mu_num, mu_den = ((r - 1) * t) ** 2, p**2
    for i, a in enumerate(distinct):
        for j, b in enumerate(distinct):
            sums = Counter((x + y) % r for x in a for y in b)
            collision = sum(v * v for v in sums.values())
            scores[i, j] = (
                r * collision * mu_den**2
                + 64 * (len(a) * len(b) * mu_den - mu_num) ** 2
            )
    label = np.array([lookup[v] for v in mask])
    objective = scores[label[:, None], label[None, :]]
    active = [np.arange(len(words)), np.arange(len(words))]
    words = np.array(words)
    checks = 0
    for block in (0, 1):
        seed = json.loads((path / f"seed{block}.json").read_text())
        for slot in range(4):
            for bit in range(2, -1, -1):
                part = (words[active[block], slot] >> bit) & 1
                groups = [active[block][part == choice] for choice in (0, 1)]
                totals = []
                for group in groups:
                    left, right = (
                        (group, active[1]) if block == 0 else (active[0], group)
                    )
                    totals.append(int(objective[np.ix_(left, right)].sum()))
                gap = totals[0] * len(groups[1]) - totals[1] * len(groups[0])
                choice = int(not len(groups[0]) or (len(groups[1]) and gap > 0))
                reported, signed = seed["decisions"][slot][2 - bit]
                assert choice == reported, (block, slot, bit, choice, reported)
                if len(groups[0]) and len(groups[1]):
                    from fractions import Fraction

                    assert (gap == 0) == (Fraction(signed) == 0)
                active[block] = groups[choice]
                checks += 1
    print(
        f"All {checks} seed bits agree with direct averaging over {objective.size:,} full seeds."
    )


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
