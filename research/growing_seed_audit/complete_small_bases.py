"""Exact native bases and quotient classes on the existing supplied-arity controls."""

from collections import Counter
from fractions import Fraction
from math import prod
from pathlib import Path
import json
import sys

from flint import fmpq_mat, nmod_mat


def greedy(candidates, augmented):
    if not candidates:
        return []
    rows = [list(v) + [1] if augmented else v for _, v in candidates]
    echelon, rank = fmpq_mat(rows).transpose().rref()
    indices = []
    j = 0
    for i in range(rank):
        while not echelon[i, j]:
            j += 1
        indices.append(j)
        j += 1
    return [candidates[j] for j in indices]


def suffix_bases(blocks, r):
    sizes = [len(b) for b in blocks]
    offsets = [sum(n - 1 for n in sizes[:i]) for i in range(len(blocks))]
    dimension = sum(n - 1 for n in sizes)
    states = {0: [(0, (0,) * dimension)]}
    slots = [(i, s) for s in (-1, 1) for i in range(len(blocks)) for _ in range(2)]
    stride = 1
    covering = None
    for t, (i, sign) in enumerate(reversed(slots), 1):
        children = [[] for _ in range(r)]
        for j, v in enumerate(blocks[i]):
            for total, group in states.items():
                dest = children[(total + sign * v) % r]
                for key, vec in group:
                    new = list(vec)
                    if j:
                        new[offsets[i] + j - 1] += sign
                    dest.append((key + j * stride, tuple(new)))
        previous = set(states)
        states = {g: greedy(c, True) for g, c in enumerate(children) if c}
        if covering is None and len(states) == r:
            assert t <= 2 * len(blocks)
            holes = set(range(r)) - previous
            ranks = Counter()
            core_dim = dimension - offsets[i]
            for g in holes:
                basis = greedy(states[g], False)
                assert all(
                    sum(v[offsets[i] : offsets[i] + sizes[i] - 1])
                    == (1 if t % 2 else 2)
                    for _, v in basis
                )
                ranks[core_dim - len(basis)] += 1
            covering = dict(
                free_slots=t,
                prior_holes=len(holes),
                core_dimension=core_dim,
                core_deficit_histogram=ranks,
            )
        stride *= sizes[i]
    return states, offsets, covering


def verify(item):
    r = item["order"]
    blocks = [[(v - b[0]) % r for v in b] for b in item["masks"]]
    states, offsets, covering = suffix_bases(blocks, r)
    mass = prod(map(len, blocks))
    target_keys = mass**2
    dim = sum(len(b) - 1 for b in blocks)
    eta_counts = Counter()
    defect_counts = Counter()
    left_source = 0
    for shift in range(1, r):
        selected = greedy(states[shift], False)
        assert len(selected) == dim
        left_source += int(any(key >= target_keys for key, _ in selected))
        rows = [v for _, v in selected]
        lambdas = [v for b in blocks for v in b[1:]]
        assert all(sum(x * y for x, y in zip(v, lambdas)) % r == shift for v in rows)
        # Verify the selected row directly from the original source-target key.
        for key, vec in selected:
            reconstructed = [0] * dim
            for sign in (1, -1):
                for i in reversed(range(len(blocks))):
                    for _ in range(2):
                        key, j = divmod(key, len(blocks[i]))
                        if j:
                            reconstructed[offsets[i] + j - 1] += sign
            assert not key and tuple(reconstructed) == vec
        kernel, d = nmod_mat([list(v) for v in rows], r).nullspace()
        modes = []
        for i, b in enumerate(blocks):
            labels = [(0,) * d]
            labels.extend(
                tuple(int(kernel[offsets[i] + j, k]) for k in range(d))
                for j in range(len(b) - 1)
            )
            modes.append(max(Counter(labels).values()))
        eta_counts[str(Fraction(prod(modes), mass))] += 1
        defect_counts[d] += 1
    return dict(
        arity=item["arity"],
        order=r,
        dimension=dim,
        shifts_requiring_a_later_source=left_source,
        defect_histogram=defect_counts,
        eta_histogram=eta_counts,
        first_covering_suffix=covering,
    )


if __name__ == "__main__":
    inputs = json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps([verify(i) for i in inputs], indent=2))
