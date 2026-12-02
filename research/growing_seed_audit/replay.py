"""Exact bitwise replay for a two-block prime-order curve. Large intermediates go in a scratch directory."""

from pathlib import Path
import json
import subprocess
import sys
from fractions import Fraction as F
import numpy as np

P, R, T = 4190677, 4194403, 8186
HERE = Path(__file__).resolve().parent
DIR = Path(sys.argv[1]).resolve()
if (DIR / "config.json").exists():
    cfg = json.loads((DIR / "config.json").read_text())
    P, R, T = cfg["p"], cfg["r"], cfg["T"]
MU = F(((R - 1) * T) ** 2, P**2)


def arr(name, dtype=np.int64):
    return np.fromfile(DIR / (name + ".bin"), dtype)


def native(*ops):
    subprocess.run(
        [str(DIR / "moments.exe"), ops[0], str(DIR), *map(str, ops[1:])], check=True
    )


def gpu(*ops):
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HERE / "gpu_sums.py"),
            ops[0],
            str(DIR),
            *map(str, ops[1:]),
        ],
        check=True,
    )


def exactsum(a):
    if not len(a):
        return 0
    bound = max(int(a.max()), -int(a.min()), 1)
    step = min(len(a), (2**62) // bound)
    return sum(int(a[j : j + step].sum(dtype=np.int64)) for j in range(0, len(a), step))


def bitmin(parts, first):
    lo = 0
    trace = []
    for bit in reversed(range(P.bit_length())):
        mid = lo + (1 << bit)
        hi = mid + (1 << bit)
        left_start, left_end = max(first, lo), min(P, mid)
        right_start, right_end = max(first, mid), min(P, hi)
        nl = max(0, left_end - left_start)
        nr = max(0, right_end - right_start)
        if not nl:
            decision = 1
            gap = None
        elif not nr:
            decision = 0
            gap = None
        else:
            gap = sum(
                c
                * (
                    exactsum(a[left_start:left_end]) * nr
                    - exactsum(a[right_start:right_end]) * nl
                )
                for c, a in parts
            )
            decision = int(gap > 0)
        trace.append([decision, str(gap) if gap is not None else None])
        if decision:
            lo = mid
    return lo, trace


def rolling(a):
    x = np.r_[np.int64(0), np.cumsum(np.r_[a, a[: T - 1]], dtype=np.int64)]
    return x[T:] - x[:-T]


def in_beta_order(x):
    return np.r_[x[0], x[:0:-1]]


def replay(i):
    tag = "same" if i == 0 else "first_corr"
    raw = arr(tag, np.int32)
    if i == 0:
        den = P**2 * (P - 1)
        h1 = F(T * (T - P), den)
        h0 = F((R - 2) * T * T * (P - 1), den) + h1 * int(raw[1])
        diag = F((R - 1) * T, P)
    else:
        h0 = int(raw[1])
        h1 = 1
        diag = int(raw[0])
    h = raw.astype(np.int64) - int(raw[1])
    h[0] = 0
    s2 = diag + (R - 1) * h0 + h1 * exactsum(h)
    C = 64 * s2 + R * h0
    J = R * h1
    D = R * (diag - h0) - 128 * MU * diag
    if not (DIR / (tag + "_hist.bin")).is_file():
        gpu("hist", tag)
    native("scores", tag + "_hist", 2)
    alpha, atra = bitmin(
        [(C, arr("ncenter_scores")), (J, arr(tag + "_hist_scores"))], 1
    )
    print("block", i + 1, "alpha", alpha, flush=True)
    gpu("windows", tag, alpha, "win")
    idx = arr("index", np.int32)
    xx = np.flatnonzero(idx >= 0)
    addr = np.full(P, -1, np.int32)
    addr[(xx * alpha) % P] = idx[xx]
    avail = addr >= 0
    n = rolling(avail)
    nsq = n * n
    head = addr[:T]
    head = head[head >= 0]
    energy0 = sum(int(h[(head - g) % R].sum()) for g in head)
    win = arr("win", np.int32).reshape((-1, 2)).astype(np.int64)
    delta = 2 * (np.roll(win[:, 1], -T) - win[:, 0])
    assert exactsum(delta) == 0
    selfpart = np.r_[np.int64(energy0), energy0 + np.cumsum(delta[:-1], dtype=np.int64)]
    h.tofile(DIR / "h.bin")
    co = np.zeros(R, dtype=np.int64)
    co[(-idx[xx]) % R] = 1
    pieces = []
    betas = []
    traces = []
    for e in (0, 1):
        theta = F(T, P) if e == 0 else 1
        co.tofile(DIR / "co.bin")
        native("cross", "h", "co", "cv")
        cv = arr("cv")
        lookup = np.zeros(P, dtype=np.int64)
        sgn = 1 if e == 0 else -1
        lookup[avail] = cv[(sgn * addr[avail]) % R]
        accum = rolling(lookup)
        # Rolling differences must be exact even if the cumulative sum temporarily wraps modulo 2^64.
        assert T * max(abs(int(cv.min())), abs(int(cv.max()))) < 2**63
        beta, btra = bitmin(
            [
                (C, in_beta_order(nsq)),
                (J, in_beta_order(selfpart)),
                (2 * J * theta, in_beta_order(accum)),
                (D + 2 * C * theta * int(co.sum()), in_beta_order(n)),
            ],
            0,
        )
        print("block", i + 1, "parity", e, "beta", beta, flush=True)
        g = addr[(np.arange(T) - beta) % P]
        g = g[g >= 0].astype(np.int64)
        assert len(g) == n[-beta % P]
        z = (sgn * g) % R
        pieces.append(z)
        betas.append(beta)
        traces.extend([atra, btra])
        if e == 0:
            co.fill(0)
            co[z] = 1
    block = np.concatenate(pieces)
    assert len(set(block.tolist())) == len(block)
    (DIR / ("F" + str(i) + ".json")).write_text(
        json.dumps(block.tolist()), encoding="utf-8"
    )
    (DIR / ("seed" + str(i) + ".json")).write_text(
        json.dumps(dict(words=[[alpha, b] for b in betas], decisions=traces)),
        encoding="utf-8",
    )
    if i == 0:
        flag = np.zeros(R, dtype=np.int64)
        flag[block] = 1
        flag.tofile(DIR / "first.bin")
        native("corr", "first")
    return block


if __name__ == "__main__":
    replay(int(sys.argv[2]))
