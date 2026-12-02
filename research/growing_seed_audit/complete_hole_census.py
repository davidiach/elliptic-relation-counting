"""Check the remaining native pivots after every saved three-slot rank certificate."""

import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import fmpq_mat, fmpz_mat


def independent(row, echelon):
    v = list(map(Fraction, row))
    for pivot in sorted(echelon):
        if v[pivot]:
            scale = v[pivot]
            v = [x - scale * y for x, y in zip(v, echelon[pivot])]
    for i, x in enumerate(v):
        if x:
            echelon[i] = [value / x for value in v]
            return True
    return False


def check(directory):
    lines = (directory / "masks.txt").read_text().splitlines()
    r, na, nb = map(int, lines[0].split())
    a, b = [np.array(list(map(int, line.split()))) for line in lines[1:]]
    a, b = (a - a[0]) % r, (b - b[0]) % r
    assert len(set(a)) == na and len(set(b)) == nb
    pos = np.full(r, -1, dtype=np.int32)
    pos[b] = np.arange(nb)
    ordinals = np.arange(nb)
    support = np.zeros(r, dtype=bool)
    for i, value in enumerate(b):
        support[(value + b[i:]) % r] = True
    census = np.loadtxt(directory / "hole_ranks.txt", dtype=int)
    assert np.array_equal(census[:, 0], np.flatnonzero(~support))
    ranks, modes, determinants, exceptions = Counter(), Counter(), Counter(), []
    for shift, absent, _, lower, upper in census.tolist():
        assert lower == upper
        missing_a = np.flatnonzero(~support[(shift - a) % r])[1:].tolist()
        assert len(missing_a) == absent
        missing_b = []
        if lower < nb - 1:
            visible = np.zeros(nb, dtype=bool)
            for av in a[1:]:
                visible |= pos[(shift - av - b) % r] >= 0
            missing_b = np.flatnonzero(~visible).tolist()
            assert 0 not in missing_b and len(missing_b) == nb - 1 - lower
            exceptions.append([shift, missing_b])
        # The certified core spans exactly its visible coordinates over Q.
        h = len(missing_a) + len(missing_b)
        ranks[h] += 1
        omitted = set(missing_a)
        z_a = np.ones(na, dtype=np.int64)
        z_a[0] = 0
        z_a[missing_a] = 0
        z_b = np.zeros(nb, dtype=np.int64)
        rows, rhs, echelon = [], [], {}
        for i in range(1, na):
            if len(rows) == h:
                break
            totals = (shift - a[i] - a) % r
            if i in omitted:
                candidates = np.flatnonzero(support[totals])
            else:
                possible = np.zeros(na, dtype=bool)
                possible[missing_a] = True
                for k in missing_b:
                    possible |= pos[(totals - b[k]) % r] >= 0
                candidates = np.flatnonzero(possible & support[totals])
            for j in candidates.tolist():
                if missing_b:
                    mates = pos[(totals[j] - b) % r]
                    pairs = [(x, int(mates[x])) for x in ordinals[mates >= ordinals].tolist()]
                else:
                    # Every last pair has the same projection and right side.
                    pairs = [(-1, -1)]
                for x, y in pairs:
                    row = [int(k == i) + int(k == j) for k in missing_a]
                    row.extend(int(k == x) + int(k == y) for k in missing_b)
                    if independent(row, echelon):
                        rows.append(row)
                        rhs.append(1 - int(z_a[i]) - int(z_a[j]))
                if len(rows) == h:
                    break
        assert len(rows) == h, (shift, "basis unfinished at first source")
        det = abs(int(fmpz_mat(rows).det())) if h else 1
        assert det % r
        determinants[det] += 1
        if h:
            solution = fmpq_mat(rows).solve(fmpq_mat([[v] for v in rhs]))
            z = [
                int(value.numerator) * pow(int(value.denominator), -1, r) % r
                for value in solution.entries()
            ]
            assert all((sum(c * u for c, u in zip(row, z)) - target) % r == 0
                       for row, target in zip(rows, rhs))
            z_a[missing_a] = z[:len(missing_a)]
            z_b[missing_b] = z[len(missing_a):]
        u, v = (a - shift * z_a) % r, (b - shift * z_b) % r
        largest = [int(np.unique(scores, return_counts=True)[1].max()) for scores in (u, v)]
        modes[largest[0] * largest[1]] += 1
    return dict(order=r, mass=na*nb, holes=len(census), core_deficits=dict(sorted(ranks.items())),
                tail_exceptions=exceptions, residual_abs_determinants=dict(sorted(determinants.items())),
                eta_upper_numerators_over_mass=dict(sorted(modes.items())))


if __name__ == "__main__":
    print(json.dumps([check(Path(arg)) for arg in sys.argv[1:]], indent=2))
