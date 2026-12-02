"""Independent prefix and quotient check using Python integers. No GPU or third-party packages."""

import json
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys


def verify(case):
    path = Path(case)
    record = json.loads((path / "result.json").read_text())
    header, first, last = (path / "masks.txt").read_text().splitlines()
    r, na, nb = map(int, header.split())
    a, b = (list(map(int, line.split())) for line in (first, last))
    cert = record["certificate"]
    assert (len(set(a)), len(set(b))) == (na, nb) and len(a) == na and len(b) == nb
    reference, generator = b[0], cert["generator_index"]
    position = {v: i for i, v in enumerate(b)}

    def pairs(j, anchor):
        target = (2 * a[0] + 2 * reference + generator - a[anchor] - a[j]) % r
        for x, xv in enumerate(b):
            y = position.get((target - xv) % r, -1)
            if y >= x:
                yield x, y

    n = cert["prefix_length"]
    u = {0: 0}
    w = [0] + [(2 * (v - reference) - generator) % r for v in b[1:]]
    pivots = {}
    raw = 0
    for j in range(n):
        base = None
        for x, y in pairs(j, 0):
            assert x and y
            u[j] = 2 * (a[j] - a[0]) % r
            assert (u[j] + w[x] + w[y]) % r == 0
            raw += 1
            row = (1 << x) ^ (1 << y)
            if base is None:
                base = row
            elif len(pivots) < nb - 2:
                row ^= base
                while row:
                    k = row.bit_length()
                    if k not in pivots:
                        pivots[k] = row
                        break
                    row ^= pivots[k]
    assert 1 in u and raw == cert["prefix_rows_checked"] and len(pivots) == nb - 2
    assert raw and len(u) == cert["active_first_labels"]
    if n < na:
        assert next(pairs(n, 0))[0] == 0
    counts = []
    reference_pivots = 0
    for anchor in (0, 1):
        added = 0
        for j in range(na):
            if j in u:
                continue
            edge = next(pairs(j, anchor), None)
            if edge:
                x, y = edge
                reference_pivots += int(x == 0)
                u[j] = (-u[anchor] - w[x] - w[y]) % r
                added += 1
                assert (u[j] - 2 * (a[j] - a[0])) % r in {
                    0,
                    (-generator) % r,
                    (-2 * generator) % r,
                }
        counts.append(added)
    assert len(u) == na and counts == cert["later_unit_pivots"]
    modes = [max(Counter(col).values()) for col in (u.values(), w)]
    assert modes == cert["scalar_modes"]
    upper = Fraction(modes[0] * modes[1], na * nb)
    assert upper == Fraction(record["eta_upper_bound"])
    print(
        f"order {r}: {raw} prefix rows, contrast rank {len(pivots)}, "
        f"{reference_pivots} later pivots using the last reference, modes {modes}, eta <= {upper}"
    )


if __name__ == "__main__":
    for case in sys.argv[1:]:
        verify(case)
