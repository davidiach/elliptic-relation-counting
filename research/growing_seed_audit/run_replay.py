"""Rebuild a case from its public curve in a Visual Studio x64 Native Tools prompt."""

import json
from math import isqrt
from pathlib import Path
import subprocess
import sys

import numpy as np


CASES = {
    13: dict(p=7, curve_b=3, bx=1, by=2, root=3),
    4194403: dict(p=4190677, curve_b=2, bx=1, by=1711581, root=2),
    5000011: dict(p=4997533, curve_b=11, bx=1, by=632967, root=2),
}


def run(r, work):
    here = Path(__file__).resolve().parent
    work = Path(work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        raise ValueError(
            "Use an empty scratch directory to avoid mixing different replays"
        )
    cfg = dict(CASES[r], r=r)
    q = max(8192, 1 + isqrt(16 * r - 1))
    t = 3 if r == 13 else (cfg["p"] * q + r - 2) // (r - 1)
    cfg.update(q=q, T=t)
    (work / "config.json").write_text(json.dumps(cfg))
    keys = dict(
        FIELD="p",
        ORDER="r",
        WIDTH="T",
        CURVEB="curve_b",
        BASEX="bx",
        BASEY="by",
        PRIMITIVE="root",
    )
    definitions = [f"/D{k}={cfg[v]}" for k, v in keys.items()]
    for name, options in [("moments", definitions), ("prefix_certificate", [])]:
        subprocess.run(
            [
                "cl",
                "/nologo",
                "/O2",
                "/EHsc",
                "/std:c++17",
                "/openmp",
                *options,
                str(here / (name + ".cpp")),
            ],
            cwd=work,
            check=True,
        )
    binary = str(work / "moments.exe")
    subprocess.run([binary, "prepare", str(work)], check=True)
    xcounts = np.fromfile(work / "xcounts.bin", np.int32).astype(np.int64)
    xcounts -= xcounts[1]
    xcounts[0] = 0
    xcounts.tofile(work / "ncenter.bin")
    subprocess.run([binary, "scores", str(work), "ncenter", "2"], check=True)
    for i in (0, 1):
        subprocess.run(
            [sys.executable, "-B", str(here / "replay.py"), str(work), str(i)],
            check=True,
        )
    if r == 13:
        subprocess.run(
            [sys.executable, "-B", str(here / "check_small_replay.py"), str(work)],
            check=True,
        )
        return
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(here / "finalize_case.py"),
            str(work),
            str(work / "prefix_certificate.exe"),
        ],
        check=True,
    )
    subprocess.run(
        [sys.executable, "-B", str(here / "verify_prefix.py"), str(here / f"case_{r}")],
        check=True,
    )


if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2])
