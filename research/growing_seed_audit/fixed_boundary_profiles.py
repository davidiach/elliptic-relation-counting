"""Exact fixed-boundary rank and completion checks on scaled CE controls."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod

import numpy as np
from flint import fmpz_mat

from joint_hole_rank import completed, rank, split_options, trial


def subtract(row, reference):
    return tuple(x - y for x, y in zip(row, reference))


def fixed_boundary(case, shift):
    r, t = case["r"], case["slots"]
    assert t % 2 and shift in {hole["shift"] for hole in case["holes"]}
    blocks = [[(x - b[0]) % r for x in b] for b in case["masks"]]
    active = blocks[-((t + 1) // 2) :]
    options = [split_options(b, 1 if i == 0 else 2, r) for i, b in enumerate(active)]
    rows, representatives = defaultdict(list), defaultdict(list)
    local = []
    for sums in product(*options):
        if sum(sums) % r != shift:
            continue
        boundary = sums[0]
        pair_lists = [o[s] for o, s in zip(options[1:], sums[1:])]
        ref = [vs[0] for vs in pair_lists]
        baseline = sum(ref, ())
        representatives[boundary].append(baseline)
        rows[boundary].extend(sum(terms, ()) for terms in product(*pair_lists))
        for i, vs in enumerate(pair_lists):
            for v in vs[1:]:
                alternative = ref.copy()
                alternative[i] = v
                local.append(subtract(sum(alternative, ()), baseline))
    differences = {a: [subtract(v, vs[0]) for v in vs[1:]] for a, vs in rows.items()}
    tail = sum(differences.values(), [])
    centered = [subtract(v, vs[0]) for vs in representatives.values() for v in vs[1:]]
    assert rank(local + centered) == rank(tail)
    width = [len(b) - 1 for b in active[1:]]
    pair_ranks = []
    for i, j in combinations(range(len(width)), 2):
        cols = [k for b in (i, j) for k in range(sum(width[:b]), sum(width[: b + 1]))]
        pair_ranks.append(rank([[v[k] for k in cols] for v in tail]))
    completion = completed(blocks, r, shift)
    print(
        f"p={case['p']} m={case['m']} P={shift} profiles={sum(map(len, representatives.values()))}"
        f" widths={width} local={rank(local)} within-boundary joint={rank(tail) - rank(local)}"
        f" pair projections={pair_ranks} det={completion['basis_determinant']}"
        f" eta={completion['eta']}"
    )
    return differences, rows, pair_ranks, completion


def verify_target_keys(case, shift, completion):
    """Check every intervening native key against the exact previous row span."""
    r = case["r"]
    blocks = [np.array([(x - b[0]) % r for x in b]) for b in case["masks"]]
    widths = [len(b) - 1 for b in blocks]
    dimension = sum(widths)
    keys = completion["selected_keys"]
    assert len(keys) == dimension and keys[-1] < prod(map(len, blocks)) ** 2
    basis = []
    admitted = 0
    start = 0
    for pivot in keys:
        if basis:
            k, nullity = fmpz_mat(basis).nullspace()
            assert nullity == dimension - len(basis)
            exact = [[int(k[i, j]) for j in range(nullity)] for i in range(dimension)]
            # Every scanned row is a target and has l1 norm at most 2m.
            assert 2 * len(blocks) * max(abs(x) for col in exact for x in col) < 2**63
            kernel = np.array(exact, dtype=np.int64)
        else:
            kernel = np.eye(dimension, dtype=np.int64)
        for lo in range(start, pivot + 1, 131072):
            end = min(pivot + 1, lo + 131072)
            key = np.arange(lo, end, dtype=np.int64)
            total = np.zeros_like(key)
            indices = []
            for b in reversed(blocks):
                key, second = np.divmod(key, len(b))
                key, first = np.divmod(key, len(b))
                total += b[first] + b[second]
                indices.append((first, second))
            keep = total % r == shift
            count = int(keep.sum())
            admitted += count
            rows = np.zeros((count, dimension), dtype=np.int64)
            offset = 0
            for width, (first, second) in zip(widths, reversed(indices)):
                first, second = first[keep], second[keep]
                for label in range(1, width + 1):
                    rows[:, offset + label - 1] = (first == label).astype(int) + (
                        second == label
                    )
                offset += width
            products = rows @ kernel
            if end == pivot + 1:
                assert keep[-1] and products[-1].any() and not products[:-1].any()
                basis.append(rows[-1].tolist())
            else:
                assert not products.any()
        start = pivot + 1
    assert int(fmpz_mat(basis).det()) == completion["basis_determinant"]
    print(
        f"Direct scan matched {len(keys)} pivots among {admitted} admissible ordered keys."
    )


def main():
    for p, curve_a, curve_b, m, shift in (
        (79, 0, 70, 5, 56),
        (29, 5, 25, 5, 17),
        (73, 0, 44, 7, 52),
        (73, 0, 44, 7, 56),
    ):
        case = trial(p, curve_b, m, curve_a)
        assert case and Fraction(case["phi"]) <= Fraction(373, 336)
        differences, rows, pair_ranks, completion = fixed_boundary(case, shift)
        if p == 79:
            basis = []
            for a in (2, 21, 50):
                for row in differences[a]:
                    if rank(basis + [row]) > len(basis):
                        basis.append(row)
            assert abs(int(fmpz_mat(basis).det())) == 67
            assert completion["eta"] == "1/3240"
        if p == 73:
            assert case["r"] == 67 and case["slots"] == 7
            assert {h["shift"] for h in case["holes"]} == {52, 56}
            assert set(rows) == {42, 53, 59} and completion["eta"] == "1"
            scores = (2, 8, 6, 1, 4, 3, 12, -6, 14)
            labels = [(x - b[0]) % 67 for b in case["masks"][-3:] for x in b[1:]]
            assert all((x + 4 * z) % 67 == 0 for x, z in zip(labels, scores))
            if shift == 56:
                for a, value in {42: 30, 53: 16, 59: 51}.items():
                    assert {
                        sum(x * y for x, y in zip(row, scores)) for row in rows[a]
                    } == {value}
                assert pair_ranks == [6, 6, 6]
                assert rank(sum(differences.values(), [])) == 8
                assert completion["basis_determinant"] == -53
                verify_target_keys(case, shift, completion)


if __name__ == "__main__":
    main()
