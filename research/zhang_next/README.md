# A smaller constant in polynomial space and a sharp count at one-third time

> [Latest comparison and review guide](../zhang_round3/README.md) · This directory preserves an earlier stage of the argument. Later notes sharpen the resource bounds.

Research draft for elliptic-relation-counting, 16 December 2026. Prepared with Codex. The results are mathematical arguments subject to review. The previous [source and proof audit](../zhang_rates/README.md) applies to Zhang's released theorem only.

## Main results

1. [Polynomial-space time bound](joint-clock.md). For arbitrary inputs in Zhang's bit model, the proposed leading coefficient at $L_q[1/2]$ drops from $\sqrt{24}+\sqrt{80}\simeq13.84325$ to $3\sqrt{21}\simeq13.74773$ under the same polynomial workspace constraint. The idea is to split only the Laurent exponent of the quotient and treat total energy as a separate weight. This does not improve the faster general coefficient $\sqrt{12}$ with larger workspace.
2. [One-third time coverage](sharp-third.md). At a specified block cap, the deterministic test and the set of all orders admitting such blocks have matching leading log losses, $5/12$ on the scale $(\log q)^{5/12}(\log\log q)^{7/12}$. The count concerns ordinary isomorphism classes over almost all prime and prime-square fields. The algorithm takes $L_q[1/3,6.5]$ time on the accepted family using the cited written lemmas. That family is a vanishing fraction. This does not solve general ECDLP in one-third time.

The first proof uses [Zhang’s Appendix G](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/poly.tex), [the earlier timing comparison](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/blocks.md) and [the separate energy treatment](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/stream-window.md). The second builds on [his two-level construction](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/nested-blocks.md). All source links to that repository are pinned at commit `50ed6776ed8af0c3823a7fe0f94edb66f8f244a2`. The stronger bounds here are proposals, with no assertion of literature priority. An audit should first check §3 of the polynomial-space note and §4 of the improved auxiliary comparison.

## Supporting arguments

| File | Role |
|---|---|
| [Endpoint constants](endpoint-constant.md) | Refined Vinogradov estimate, integrated large-value bound and the uniform dyadic calculation used for the time coefficient 6.5. |
| [Auxiliary orders](auxiliary.md) | A more conservative version with explicit exponential exceptions, plus the deletion argument used in the refined estimate. |
| [Mixed products](endpoint.md) | Matching upper and lower bounds on the retained count for one fixed sampling law with deletions. |
| [Smaller polynomial test](seed.md) | Separate prime-field aggregate regime. The test given the order takes $n^{4+o(1)}$ elementary bit time or $n^{3+o(1)}$ with fast arithmetic. These figures exclude point counting and solving. |
| [Unbounded frequencies](unbounded-grid.md) | Removes one set of short intervals from the earlier Gaussian scheme. The savings are lower order. |
| [Independent jumps](slope_obstruction.md) | A restriction on pointwise analytic approximations inside an alternative two-interval formula. |
| [Ratio gates](ratio_gate.md) | Three lower bounds under explicit assumptions. None applies to arbitrary ECDLP algorithms. |

## Reproduce the local checks

From the repository root use Lean 4.36.0-rc1, the Mathlib revision in the adjacent Lake project and Python 3.10 or later. No new Python dependencies are required for these checks.

```bash
(cd research/zhang_rates && lake update && lake exe cache get)
bash research/zhang_next/check.sh
```

For a preconfigured toolchain and Mathlib on PATH and LEAN_PATH, use `CHECK_DIRECT_LEAN=1 bash research/zhang_next/check.sh`. This was the recorded mode. The script runs six Python checks, compiles all five Lean sources with warnings as errors and checks the output against [the transcripts](evidence/). To rebuild the three-page brief, run `python3 research/zhang_next/build_brief.py` with ReportLab 4 and DejaVu fonts installed. To rerun the previous proof audit, see its separate instructions.

| Local verification | What was verified |
|---|---|
| [JointClock.lean](JointClock.lean) and [finite check](check_joint.py) | Signed quotient change, arbitrary finite weighted sums over all axes, energy, digit bounds, dimension and clock arithmetic including strict gain and optimality for the displayed cost function. Fifteen toy cones give 1,637 signed terms. |
| [SharpTrade.lean](SharpTrade.lean), [tradeoffs](check_trade.py) and [bin checks](check_bins.py) | Leading powers for a specified family of schedules, exact conditioning and finite product bookkeeping. |
| [Endpoint.lean](Endpoint.lean) and [finite check](check_endpoint.py) | Triangular savings at integer mesh points, rational margins, finite multiplicity inequalities. |
| [Slope.lean](Slope.lean) and [finite check](check_slope.py) | Selector and energy inequalities in the two-interval branch. |
| [Tail.lean](Tail.lean) and [finite check](check_tail.py) | Integer scale-count comparison and tail budgets. |

The full analytic estimates, number-theoretic inputs, complexity reductions and uniform resource bounds remain written arguments. The tests do not time the proposed algorithm or establish either theorem end to end.
