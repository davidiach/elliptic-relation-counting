"""Exact checks of power inequalities only. Logarithmic factors are excluded."""
from fractions import Fraction as Q
from math import gcd
from typing import NamedTuple


class Powers(NamedTuple):
    moment: Q
    suppression: Q
    prime_loss: Q
    inner_exception: Q
    trial: Q
    block: Q
    inner: Q

    @property
    def admissible(self):
        return self.moment < self.suppression and self.inner_exception <= self.prime_loss

    @property
    def time(self):
        return max(self.trial, self.block, self.inner)

    @property
    def loss(self):
        return max(self.prime_loss, self.inner_exception)


def powers(w):
    k = 1 - w
    return Powers(max(Q(0), k - w/2), w - k, k, w/7, 3*w/7, w/2, 4*w/7)


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O so assertions are checked.")
    test = powers(Q(7, 12))
    assert test == Powers(Q(1, 8), Q(1, 6), Q(5, 12), Q(1, 12),
                          Q(1, 4), Q(7, 24), Q(1, 3))
    assert test.suppression - test.moment == Q(1, 24)
    assert test.time == Q(1, 3) and test.loss == Q(5, 12)
    left, right = powers(Q(4, 7)), powers(Q(7, 8))
    assert left.moment == left.suppression and not left.admissible
    assert right.inner_exception == right.prime_loss and right.admissible
    assert right.time == Q(1, 2)
    assert powers(Q(2, 3)).moment == 0

    grid = sorted(Q(p, q) for q in range(1, 257)
                  for p in range(q+1) if gcd(p, q) == 1)
    candidates = []
    for w in grid:
        s = powers(w)
        assert s.admissible == (Q(4, 7) < w <= Q(7, 8))
        if s.admissible:
            assert 0 < s.trial < s.block < s.inner
            assert Q(16, 49) < s.time <= Q(1, 2)
            assert s.loss == 1 - w
            candidates.append((s.time, s.loss))

    # Each sorted prefix contains all grid schedules up to that time budget.
    candidates.sort()
    seen, best, budgets = 0, Q(1), 0
    for a in grid:
        if Q(16, 49) < a <= Q(1, 2):
            while seen < len(candidates) and candidates[seen][0] <= a:
                best = min(best, candidates[seen][1])
                seen += 1
            witness = powers(7*a/4)
            assert witness.admissible and witness.time == a
            assert witness.loss == 1 - 7*a/4 <= best
            if a == Q(1, 3):
                assert best == witness.loss == Q(5, 12)
            budgets += 1
    assert seen == len(candidates)
    print(f"{len(grid)} rational inputs in [0,1] with denominator at most 256")
    print(f"{seen} admissible schedules and {budgets} exact frontier checks passed")
    print("w = 7/12")
    for name, value in test._asdict().items():
        print(f"  {name} = {value}")
    print(f"  suppression margin = {test.suppression - test.moment}")
    print(f"  time = {test.time}, loss = {test.loss}")


if __name__ == "__main__":
    main()
