"""Check the (2m-1)-free-slot criterion on the saved two-block prescribed seeds."""

import json
from pathlib import Path
import sys
from fractions import Fraction
from collections import Counter

import numpy as np
from finalize_case import multiple


def verify(case):
    header, first, last = (case / "masks.txt").read_text().splitlines()
    r, na, nb = map(int, header.split())
    a, b = (np.array(line.split(), dtype=np.int64) for line in (first, last))
    a -= a[0]
    b -= b[0]
    a %= r
    b %= r
    assert a[0] == b[0] == 0 and len(set(a)) == na and len(set(b)) == nb
    tail = np.zeros(r, dtype=bool)
    for i, bi in enumerate(b):
        tail[(bi + b[i:]) % r] = True
    holes = np.flatnonzero(~tail)
    isolated = [int(g) for g in holes if np.all(tail[(g - a[1:]) % r])]
    index = np.full(r, -1, np.int32)
    index[b] = np.arange(nb)
    addresses = np.arange(nb)
    for g in isolated:
        pivots = {}
        pair_count = 0
        for av in a[1:]:
            mates = index[(g - av - b) % r]
            xs = addresses[mates >= addresses]
            assert xs.size
            pair_count += len(xs)
            if len(pivots) == nb - 1:
                continue
            pairs = [(int(x), int(mates[x])) for x in xs]
            x0, y0 = pairs[0]
            base = (1 << x0) ^ (1 << y0)
            for x, y in pairs[1:]:
                # Drop the reference column before elimination.
                v = ((1 << x) ^ (1 << y) ^ base) >> 1
                while v:
                    k = v.bit_length()
                    if k not in pivots:
                        pivots[k] = v
                        break
                    v ^= pivots[k]
        if len(pivots) == nb - 1:
            ua = (a - g) % r
            ua[0] = 0
            modes = [max(Counter(ua).values()), max(Counter(b).values())]
            record = json.loads((case / "result.json").read_text())
            curve = record["curve"]
            gen = multiple(g, (curve["bx"], curve["by"]), curve["p"])
            return dict(
                order=r,
                tail_holes=len(holes),
                isolated_holes=len(isolated),
                tested_shift=g,
                generator=gen,
                prefix_rows=pair_count,
                tail_contrast_rank=len(pivots),
                rational_rank=na + nb - 2,
                first_block_net_count=1,
                scalar_modes=modes,
                eta_upper=str(Fraction(modes[0] * modes[1], na * nb)),
                eta_lower=str(Fraction(1, na * nb)),
            )
    return dict(
        order=r, tail_holes=len(holes), isolated_holes=len(isolated), tested_shift=None
    )


if __name__ == "__main__":
    print(json.dumps([verify(Path(case)) for case in sys.argv[1:]], indent=2))
