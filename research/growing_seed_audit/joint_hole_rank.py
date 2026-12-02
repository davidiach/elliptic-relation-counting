"""Exact pair-profile and joint ranks in the small affine-mask arity controls."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from math import prod

from flint import fmpq_mat, fmpz_mat, nmod_mat

from complete_small_bases import greedy
from finalize_case import multiple, prime
from scaled_prefix_control import fixed_arity_seed


def rank(rows, characteristic=None):
    if not rows:
        return 0
    matrix = nmod_mat(rows, characteristic) if characteristic else fmpq_mat(rows)
    return matrix.rank()


def split_options(block, copies, r):
    options = defaultdict(list)
    for key in combinations_with_replacement(range(len(block)), copies):
        row = tuple(key.count(i) for i in range(1, len(block)))
        options[sum(block[i] for i in key) % r].append(row)
    return options


def critical(blocks, r):
    support = {0}
    m = len(blocks)
    for t in range(1, 2 * m + 1):
        j = m - (t + 1) // 2
        previous = support
        support = {(s + a) % r for s in previous for a in blocks[j]}
        if len(support) == r:
            return t, sorted(set(range(r)) - previous)
    raise ValueError("target suffix does not cover")


def analyze(blocks, r):
    t, holes = critical(blocks, r)
    j = len(blocks) - (t + 1) // 2
    active = blocks[j:]
    widths = [len(b) - 1 for b in active]
    options = [
        split_options(b, 1 if i == 0 and t % 2 else 2, r) for i, b in enumerate(active)
    ]
    profiles = defaultdict(list)
    for sums in product(*options):
        profiles[sum(sums) % r].append(sums)
    results = []
    for p in holes:
        exposed = profiles[p]
        local_ranks, marginal_ranks, representatives = [], [], []
        for i, options_i in enumerate(options):
            used = sorted({s[i] for s in exposed})
            pairs = [v for s in used for v in options_i[s]]
            diffs = [
                tuple(x - y for x, y in zip(v, options_i[s][0]))
                for s in used
                for v in options_i[s][1:]
            ]
            local_ranks.append(rank(diffs))
            marginal_ranks.append(rank(pairs))
            offset = sum(widths[:i])
            representatives.extend(
                (0,) * offset + v + (0,) * (sum(widths[i + 1 :])) for v in diffs
            )
        representatives.extend(
            tuple(x for opt, s in zip(options, sums) for x in opt[s][0])
            for sums in exposed
        )
        joint = rank(representatives)
        slope_dim = len(active) - rank(
            [[x - y for x, y in zip(sums, exposed[0])] for sums in exposed[1:]], r
        )
        raw = [
            tuple(x for part in parts for x in part)
            for sums in exposed
            for parts in product(*(opt[s] for opt, s in zip(options, sums)))
        ]
        assert rank(raw) == joint
        results.append(
            dict(
                shift=p,
                rows=len(raw),
                profiles=len(exposed),
                local=local_ranks,
                marginal=marginal_ranks,
                joint=joint,
                deficit=sum(widths) - joint,
                slope_dim=slope_dim,
                raw_rank_mod_r=rank(raw, r),
            )
        )
    return t, widths, results


def completed(blocks, r, p):
    dim = sum(len(b) - 1 for b in blocks)
    t, holes = critical(blocks, r)
    assert p in holes
    core_det = None
    offsets = [sum(len(b) - 1 for b in blocks[:i]) for i in range(len(blocks))]
    slots = [(i, sgn) for sgn in (-1, 1) for i in range(len(blocks)) for _ in range(2)]
    states = {0: [(0, (0,) * dim)]}
    stride = 1
    for depth, (i, sgn) in enumerate(reversed(slots), 1):
        children = [[] for _ in range(r)]
        for k, a in enumerate(blocks[i]):
            for s, items in states.items():
                target = children[(s + sgn * a) % r]
                for key, row in items:
                    v = list(row)
                    if k:
                        v[offsets[i] + k - 1] += sgn
                    target.append((key + k * stride, tuple(v)))
        states = {s: greedy(group, True) for s, group in enumerate(children) if group}
        stride *= len(blocks[i])
        basis = greedy(states.get(p, []), False)
        if depth == t and len(basis) == dim - offsets[i]:
            core_det = int(fmpz_mat([row[offsets[i] :] for _, row in basis]).det())
        if len(basis) == dim:
            break
    assert len(basis) == dim
    rows = [v for _, v in basis]
    labels = [x for b in blocks for x in b[1:]]
    assert all(sum(x * y for x, y in zip(v, labels)) % r == p for v in rows)
    ker, nullity = nmod_mat(rows, r).nullspace()
    modes = []
    for off, b in zip(offsets, blocks):
        col = [(0,) * nullity] + [
            tuple(int(ker[off + k, j]) for j in range(nullity))
            for k in range(len(b) - 1)
        ]
        modes.append(max(Counter(col).values()))
    return dict(
        core_determinant=core_det,
        basis_determinant=int(fmpz_mat(rows).det()),
        selected_keys=[key for key, _ in basis],
        nullity=nullity,
        modes=modes,
        eta=str(Fraction(prod(modes), prod(map(len, blocks)))),
    )


def trial(p, c, m, curve_a=0):
    if (4 * curve_a**3 + 27 * c * c) % p == 0:
        return None
    coords = [
        (x, y)
        for x in range(p)
        for y in range(p)
        if (y * y - x**3 - curve_a * x - c) % p == 0
    ]
    r = 1 + len(coords)
    if not prime(r) or r < 7:
        return None
    q = next(k for k in range(1, r) if k**m >= 16 * r)
    width = (p * q + r - 2) // (r - 1)
    seed, masks, phi = fixed_arity_seed(p, r, coords[0], width, m, curve_a)
    blocks = [[(v - b[0]) % r for v in b] for b in masks]
    t, dims, holes = analyze(blocks, r)
    return dict(
        p=p,
        curve_a=curve_a,
        c=c,
        r=r,
        base=coords[0],
        m=m,
        width=width,
        seed=seed,
        masks=masks,
        phi=str(phi),
        slots=t,
        dimensions=dims,
        holes=holes,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("p", type=int)
    parser.add_argument("c", type=int)
    parser.add_argument("m", type=int)
    parser.add_argument("--curve-a", type=int, default=0)
    parser.add_argument("--complete", type=int, metavar="SHIFT")
    args = parser.parse_args()
    case = trial(args.p, args.c, args.m, args.curve_a)
    if case and args.complete is not None:
        blocks = [[(v - b[0]) % case["r"] for v in b] for b in case["masks"]]
        assert args.complete in {h["shift"] for h in case["holes"]}
        case["shift"] = args.complete
        case["generator_xy"] = multiple(
            args.complete, case["base"], args.p, args.curve_a
        )
        case["completed"] = completed(blocks, case["r"], args.complete)
    print(json.dumps(case, indent=2))
