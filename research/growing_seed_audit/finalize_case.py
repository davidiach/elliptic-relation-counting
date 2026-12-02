"""Check the terminal seed directly and package the native-prefix rank certificate."""

import json
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path
import subprocess
import sys

import numpy as np


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def add(u, v, p, curve_a=0):
    if u is None:
        return v
    if v is None:
        return u
    x, y = u
    w, z = v
    if x == w and (y + z) % p == 0:
        return None
    slope = (
        (3 * x * x + curve_a) * pow(2 * y, -1, p) if u == v else (z - y) * pow(w - x, -1, p)
    ) % p
    h = (slope * slope - x - w) % p
    return h, (slope * (x - h) - y) % p


def multiple(n, point, p, curve_a=0):
    value = None
    while n:
        if n & 1:
            value = add(value, point, p, curve_a)
        point = add(point, point, p, curve_a)
        n //= 2
    return value


def main(scratch, executable):
    scratch = Path(scratch).resolve()
    cfg = json.loads((scratch / "config.json").read_text())
    p, r, t = cfg["p"], cfg["r"], cfg["T"]
    q = max(8192, 1 + isqrt(16 * r - 1))
    assert q == cfg["q"] > 8192 and t == (p * q + r - 2) // (r - 1)
    base = cfg["bx"], cfg["by"]
    assert prime(r) and prime(p) and cfg["curve_b"] % p
    assert (base[1] ** 2 - base[0] ** 3 - cfg["curve_b"]) % p == 0
    assert multiple(r, base, p) is None and 2 * r > p + 1 + isqrt(4 * p)
    idx = np.fromfile(scratch / "index.bin", np.int32)
    assert len(idx) == p
    seeds = [json.loads((scratch / f"seed{i}.json").read_text()) for i in (0, 1)]

    def mask(words):
        blocks = []
        for parity, (alpha, beta) in enumerate(words):
            x = (pow(alpha, -1, p) * (np.arange(t, dtype=np.int64) - beta)) % p
            found = idx[x]
            even = found[found >= 0].astype(np.int64)
            blocks.append((-even) % r if parity else even)
        return np.concatenate(blocks)

    a, b = (mask(seed["words"]) for seed in seeds)
    for i, block in enumerate((a, b)):
        assert block.tolist() == json.loads((scratch / f"F{i}.json").read_text())
        assert len(block) == len(set(block.tolist()))
        for trace, word in zip(seeds[i]["decisions"], sum(seeds[i]["words"], [])):
            assert int("".join(str(bit) for bit, gap in trace), 2) == word
            assert all(
                gap is None or (Fraction(gap) > 0) == bool(bit) for bit, gap in trace
            )
    # Enumerate the genuine ordered pairs of retained points, independently of both moment transforms.
    counts = np.zeros(r, np.int64)
    for u in a:
        counts[(u + b) % r] += 1
    mu = Fraction(((r - 1) * t) ** 2, p**2)

    def volume(hist):
        mass = int(hist.sum())
        collisions = int(hist @ hist)
        return mass, collisions, r * collisions + 64 * (mass - mu) ** 2

    mass, collisions, objective = volume(counts)
    phi = objective / mu**2
    chisq = Fraction(r * collisions, mass**2) - 1
    assert (
        mass == len(a) * len(b) and phi <= Fraction(373, 336) and chisq < Fraction(1, 7)
    )
    words = seeds[1]["words"]
    alpha, beta = words[1]
    start = beta & ~7
    scores = []
    for candidate in range(start, min(start + 8, p)):
        other = mask([words[0], [alpha, candidate]])
        trial = counts.copy()
        for v in np.setdiff1d(other, b):
            trial[(a + v) % r] += 1
        for v in np.setdiff1d(b, other):
            trial[(a + v) % r] -= 1
        scores.append(volume(trial)[2])
    crosschecks = []
    for bit in (2, 1, 0):
        lo = (beta - start) >> (bit + 1) << (bit + 1)
        mid = lo + (1 << bit)
        left, right = scores[lo:mid], scores[mid : mid + (1 << bit)]
        if not right:
            continue
        gap = sum(left) * len(right) - sum(right) * len(left)
        assert gap == Fraction(seeds[1]["decisions"][-1][-1 - bit][1])
        crosschecks.append(dict(bit=bit, direct_gap=str(gap)))
    assert len(crosschecks) == 3
    dest = Path(__file__).resolve().parent / f"case_{r}"
    dest.mkdir(exist_ok=True)
    masks_file = dest / "masks.txt"
    masks_file.write_text(
        f"{r} {len(a)} {len(b)}\n"
        + " ".join(map(str, a))
        + "\n"
        + " ".join(map(str, b))
        + "\n"
    )
    rank = subprocess.run(
        [str(Path(executable).resolve()), str(masks_file)],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    cert = json.loads(rank.stdout)
    gen = cert["generator_index"]
    assert gen and multiple(gen, base, p) is not None
    eta_bound = Fraction(prod(cert["scalar_modes"]), mass)
    result = dict(
        curve=cfg,
        generator=list(multiple(gen, base, p)),
        seed=[s["words"] for s in seeds],
        block_sizes=[len(a), len(b)],
        product_mass=mass,
        collisions=collisions,
        supported_group_values=int(np.count_nonzero(counts)),
        chi_squared=str(chisq),
        potential=str(phi),
        terminal_bit_crosschecks=crosschecks,
        certificate=cert,
        eta_lower_bound=str(Fraction(1, mass)),
        eta_upper_bound=str(eta_bound),
    )
    for file, data in [("result", result), ("decisions", seeds)]:
        (dest / f"{file}.json").write_text(
            json.dumps(data, indent=2) + "\n", encoding="utf-8"
        )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:])
