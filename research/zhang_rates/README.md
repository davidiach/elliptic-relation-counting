# Checking Zhang's proof and testing the one-third target

> [Latest comparison and review guide](../zhang_round3/README.md) · This directory preserves an earlier stage of the argument. Later notes sharpen the resource bounds.

**16 December 2026 · Research notes for elliptic-relation-counting.** The linked search proof passed two external kernels. I obtained no general $L_q[1/3]$ algorithm or smaller leading time constant. These are exploratory mathematical results prepared with Codex. The new arguments have not received independent human review.

## Which bound was checked?

The original [fixed-shift result in this repository](https://github.com/davidiach/elliptic-relation-counting/blob/6085626a2099dd8538639da3411ebddc711d964c/MAIN_RESULT.md) gives conditional expected time $2^{O(n/(\log_2 n)^{1/4})}$ for prime-order curves over prime fields. Zhang's exported theorem gives a stronger general worst-case bound. It uses no LZR hypothesis. Neither result implies that finite parameter sizes are tractable.

| Claim | Evidence | Scope |
| --- | --- | --- |
| Deterministic $L_q[1/2,c]$ for some $c>0$ | Nanoda and con-leche in verified mode accepted the [linked export](https://github.com/kzoacn/math/releases/tag/ec-dlog-lean-v1) twice. [Declaration inventory](evidence/inspect.txt) · [Statement checks](evidence/semantics.txt) | One fixed single-tape machine and clock depending on field size, on valid explicit inputs, least nonnegative answer or failure. |
| Explicit $c=\sqrt{12}$ | Separate [December 16 paper](https://github.com/kzoacn/math/tree/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026). See its [scope statement](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex). | Written, different algorithm. No end-to-end certificate from this replay. |
| $L_q[1/3]$ for arbitrary inputs | Open in this investigation. | No improvement to the general time exponent. |

[Source check](evidence/release_check.txt) matched 566 Git blobs and the 506 local module digests in the verification inventory. [Nanoda](evidence/nanoda.txt) checked 81,097 declarations. [Con-leche](evidence/con-leche.txt) accepted 78,383 in verified mode. The checkers account for inductive blocks differently. The only listed axioms were propositional extensionality, classical choice and quotient soundness.

The 169,758,701-byte statement is an exact prefix of the 678,749,903-byte proof. Both proof roots link directly to the expected propositions. [The independent inspection](audit_semantics.py) follows selected exported terms for the field, inputs, group operation, output, halting, rate and quantifier order. It drops some implicit arguments and universe information. Kernel checking supplies type validation. The result is a replay of the archived proof. This run did not compile the source again or regenerate the export. It does not separately certify the order-returning root, the numerical constant or the short-annihilator corollary.

## What the experiments and proofs change

1. [Branch recovery](branch.md) shows that a universal linear projection of a sufficiently rich class of ordinary elliptic nets needs at least $2^{s-7}$ separate branches for $s$ independently deformed columns. A seven-column example attains the exceptional count. [Endpoint recovery](endpoint.md) isolates three cases where asking for a single scalar is still costly. The general finite-field search is outside these lower bounds.
2. [Digit carries](carry.md) proves by a nonzero integer minor that no redesign of the common rational weights on the independent prefix works for three or more paired digits at radix five. For three pairs, even a table ending at 360 fails. The independent bound ends at 200.
3. [Wider smoothing scales](window.md) reduce the number of short-box calls by a factor $(\Theta(\log n))^d$ in the stated regime. The [exact and numerical examples](evidence/windows.txt) compare call counts. No timing data is inferred. [Streaming](streaming.md) extends the earlier field schedule to rational denominators by applying the output functional before dividing. Assuming the cited written lemmas, working storage becomes $2^{O(\sqrt n)}$ under the same leading time bound. Earlier versions already considered small space.
4. [Averaging over prime fields](polynomial.md) and [the matching count](sharp.md) give a candidate asymptotic for ordinary classes passing a small-block test. For $p\in[X,2X]$ the aggregate is $X^2\exp(-(1+o(1))R)$ at the tightened threshold, with $R=(\log X)(\log\log\log X)/\log\log X$. This can be a vanishing fraction. The inference of polynomial time on accepted inputs requires the separate written short-annihilator bound.

The Lean files check individual components. [Branch.lean](Branch.lean) covers the selectors, support, residual calculation and finite budget. [Exceptional.lean](Exceptional.lean) covers the seven-column bound and the characteristic-two matrix. [Recovery.lean](Recovery.lean) covers shared records, a scalar shift and linearity before division. [Window.lean](Window.lean) covers the group count and grid inequalities. The determinant span, valuations, analytic estimates, count over fields and full resource bounds are written arguments.

## Reproduce the linked proof replay

Use Linux x86-64, Python 3.10+, Git, curl, unzip, zstd, coreutils and Bash. Take the checker executables from [Lean 4.36.0](https://github.com/leanprover/lean4/releases/tag/v4.36.0). Their exact SHA-256 digests are pinned in the script. The run used identical checker binaries from a 4.36.0-rc1 installation. The export itself was made with 4.30.0-rc2. Run from this directory, allowing several GB of temporary storage and memory.

```bash
here="$PWD"
bin="$(elan run leanprover/lean4:v4.36.0 lean --print-prefix)/bin"
work="$(mktemp -d)"
(cd "$work" && bash "$here/replay.sh" "$bin")
```

[replay.sh](replay.sh) downloads both release archives and the pinned Git tag, checks the hashes, compares the inventories and logical shapes, and executes both checkers. It leaves the files and logs in the temporary directory. Timing and the order of parallel diagnostic messages can vary. The published proof binaries are omitted from this bundle.

## Reproduce the new checks

The local lemmas use Lean 4.36.0-rc1 and the Mathlib revision pinned in [lakefile.toml](lakefile.toml). From this directory with elan and mpmath 1.3.0 installed, run

```bash
lake update
lake exe cache get
bash check.sh
```

The check script runs the five Python tests, elaborates all four Lean files with warnings as errors, and compares their output to the [recorded evidence](evidence/). To use an already prepared toolchain and Mathlib on PATH and LEAN_PATH, run `CHECK_DIRECT_LEAN=1 bash check.sh`. This was the mode used for the recorded checks. The finite tests exercise algebraic identities and bounds. They supply no measured end-to-end running time.

To regenerate the accompanying two-page summary, install ReportLab 4 and the DejaVu fonts, then run `python3 build_brief.py` from this directory.
