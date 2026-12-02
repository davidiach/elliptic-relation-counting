"""Verify a necessary conflicting final pivot on the saved unmodified Stage I masks."""

import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from finalize_case import multiple


def verify(case):
    header, first, last = (case / "masks.txt").read_text().splitlines()
    r, na, nb = map(int, header.split())
    a, b = (np.array(line.split(), dtype=np.int64) for line in (first, last))
    a = (a - a[0]) % r
    b = (b - b[0]) % r
    pos = np.full(r, -1, dtype=np.int32)
    pos[b] = np.arange(nb)
    tail = np.zeros(r, dtype=bool)
    for i, v in enumerate(b):
        tail[(v + b[i:]) % r] = True
    three_slots = np.zeros(r, dtype=bool)
    for av in a:
        three_slots |= np.roll(tail, int(av))
        if three_slots.all():
            break
    assert three_slots.all()
    holes = np.flatnonzero(~tail)
    absent = Counter()
    candidates = []
    for raw in holes:
        shift = int(raw)
        missing = 1 + np.flatnonzero(~tail[(shift - a[1:]) % r])
        absent[len(missing)] += 1
        if len(missing) == 1:
            candidates.append((shift, int(missing[0])))
    addr = np.arange(nb)
    for shift, missing in candidates:
        pivots = {}
        rows = 0
        first_b_counts = {}
        for i in range(1, na):
            mates = pos[(shift - a[i] - b) % r]
            left = addr[mates >= addr]
            if not len(left):
                assert i == missing
                continue
            rows += len(left)
            x, y = int(left[0]), int(mates[left[0]])
            first_b_counts.setdefault(int(x != 0) + int(y != 0), [i, x, y])
            if len(pivots) == nb - 1:
                continue
            ref = (1 << x) ^ (1 << y)
            for j in left[1:]:
                value = ((1 << int(j)) ^ (1 << int(mates[j])) ^ ref) >> 1
                while value:
                    k = value.bit_length()
                    if k not in pivots:
                        pivots[k] = value
                        break
                    value ^= pivots[k]
        if len(pivots) != nb - 1:
            continue
        # The prefix spans every coordinate except a[missing]. Its earliest
        # occurrence is therefore the only remaining pivot. For each i, the
        # possible partner j is fixed unless i itself is the missing label.
        pivot = None
        for i in range(1, na):
            js = range(na) if i == missing else (missing,)
            for j in js:
                total = (shift - a[i] - a[j]) % r
                if tail[total]:
                    mates = pos[(total - b) % r]
                    x = int(addr[mates >= addr][0])
                    pivot = i, j, x, int(mates[x])
                    break
            if pivot:
                break
        if not pivot:
            continue
        i, j, x, y = pivot
        assert i and j and missing in (i, j)
        assert (a[i] + a[j] + b[x] + b[y] - shift) % r == 0
        # Integer labels w solve B w = 2*1 for the genuine selected equations.
        w = np.full(na, 2, np.int64)
        w[0] = 0
        w[missing] = 1 if i == j else 0
        assert w[i] + w[j] == 2
        ua = (2 * a - shift * w) % r
        ub = 2 * b % r
        modes = [max(Counter(map(int, v)).values()) for v in (ua, ub)]
        # Save a strict mixed-count example where the simple lower bound
        # equals the certified upper bound.
        if modes != [1, 1] or len(first_b_counts) < 2:
            continue
        cfg = json.loads((case / "result.json").read_text())["curve"]
        return dict(
            order=r,
            generator_index=shift,
            generator_xy=multiple(shift, (cfg["bx"], cfg["by"]), cfg["p"]),
            first_covering_suffix_slots=3,
            nonisolated_holes_with_mandatory_count_two=len(holes) - absent[0],
            missing_label_counts_over_all_holes=dict(sorted(absent.items())),
            missing_first_label_ordinal=missing,
            missing_first_label_index=int(a[missing]),
            raw_prefix_rows_after_pair_reversals=rows,
            tail_contrast_rank_mod_2=nb - 1,
            prefix_rank=na + nb - 3,
            full_rank=na + nb - 2,
            last_pivot_ordinals=pivot,
            mandatory_rows_by_last_block_count=first_b_counts,
            first_block_net_counts=[1, 2],
            scalar_modes=modes,
            eta=str(Fraction(1, na * nb)),
        )
    raise AssertionError("No one-missing-label certificate with singleton classes")


if __name__ == "__main__":
    print(json.dumps([verify(Path(path)) for path in sys.argv[1:]], indent=2))
