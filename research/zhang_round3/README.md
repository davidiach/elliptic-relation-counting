# Faster polynomial-space bound and sharper one-third coverage

**Research draft · 16 December 2026 · Prepared with Codex for review.** The most substantial result for arbitrary inputs here is a smaller **upper** bound in polynomial workspace. The fastest unrestricted time bound in [Zhang’s December 16 paper](https://github.com/kzoacn/math/tree/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026) remains unchanged. General one-third time remains open in this investigation.

## Reading the results

Use $n=3+\lceil\log_2 q\rceil$ and $X=\sqrt{n\log_2 n}$. For half-time bounds the entries below are coefficients of $X$ in $\log_2 T$, up to $o(1)$. For one-third time the coefficient multiplies $(\log q)^{1/3}(\log\log q)^{2/3}$ in $\log T$, with natural logs. The coefficients in different rows describe different guarantees.

| Inputs and resources | Starting point | Result in these notes |
|---|---|---|
| All inputs, unrestricted workspace | $\sqrt{12}\approx3.46410$ in the December 16 paper | Unchanged. The [direct-carry obstruction](direct-carry.md) rules out one proposed reduction under explicit hypotheses. |
| All inputs, polynomial workspace, supplementary multitape model | $\sqrt{24}+\sqrt{80}\approx13.84325$ in Zhang’s appendix, then [$3\sqrt{21}$](../zhang_next/joint-clock.md) | [Block encoding](fractional-clock.md) gives **13.6346044332…**. The simpler two-index version gives $\sqrt{22}+\sqrt{80}$. |
| Accepted orders under the fixed cap in the [one-third test](../zhang_next/sharp-third.md), polynomial workspace | 6.5 in our preceding estimate | [Two moment degrees](shorter-moments.md) give **1.93** at the same cap. The test parameters change. The accepted fraction still tends to zero in the counting theorem. |
| Small characteristic $p\ge5$, $\log_2 p=O(\sqrt n)$, subject to the cited lifting and counting results | $\sqrt6$ with $O(q\,2^{-40\sqrt n})$ exceptional classes in the earlier range | [Shorter initial table](small-characteristic-reserve.md) keeps $\sqrt6$ and proposes $O_C(q\,2^{-CX})$ exceptions for every fixed $C>0$. The full stated range also uses the cited subfield theorem. |

These are comparisons of asymptotic upper bounds. The estimates neither predict a finite-size speedup nor supply a practical solver. The original [fixed-shift paper](../fixed_shift_gram/manuscript.pdf) uses a different, conditional approach based on relation matrices. Its results and proof obligations are unchanged.

## What to check first

1. **Polynomial space.** In [the block argument, §§1–3](fractional-clock.md) a pair $(w_1,w_2)$ uses $w_1=Rz_1+z_2$, $w_2=Rz_2+z_3$, with one restriction $0\le z_3<R^2$. The general construction balances the number and size of digits. Check the kernel basis, the Gaussian control after substitution and the scheduling cost in [the earlier proof](../zhang_next/joint-clock.md). A [finite-difference argument](packing-limit.md) explains the limit of this accounting for a specified class of encodings.
2. **One-third time.** Read [the original test](../zhang_next/sharp-third.md), [the spread-prime estimate](spread-auxiliary.md) and [the shorter iteration](shorter-moments.md) in that order. The intermediate coefficient is 2.2. The last step uses Ford’s recurrence before the range of his published Theorem 3 and two different full moment degrees in his Lemma 5.1. These steps merit independent review.
3. **Coverage.** For prime and prime-square field sizes outside the stated exceptions, the [tilted prime law](saddle-count.md) gives a common estimate for the log loss of the test and the log loss for all orders admitting blocks under the cap. For $L=\log X_0$ on $[X_0,2X_0]$, $B=b_0\log2$ and $k_0=L/B$, both are $k_0(\log k_0+\log\log k_0-1+o(1))$. This does not imply equality of the counts. Increasing the cap by a factor of eight gives a different tradeoff with time coefficient below $6.34$ and leading log-loss coefficient $5/96$ in place of $5/12$.
4. **Small characteristic.** [The proposed reduction](small-characteristic-reserve.md) records a short dependence whenever appending a radix point fails. The coefficients can share factors with the point order. The claims about exceptional classes rely on specialization heights, a higher-moment argument for the shifted covers and the cited modular counting algorithm.

## Why the unrestricted claim stops

[Interpolation at clustered periods](clustered.md) separates a long monomial from the short unit exponents. The resulting cost calculation suggests $\sqrt{10}$ only if two blocks of digits can share one sequence of shell weights while retaining exact normalization after a carry. [A character calculation](direct-carry.md) disproves this for products of ordinary short radial layers with the specified repeated or comparable radices. A proof of a shortcut would have to change at least one hypothesis. The other notes give limitations for [independence of the carry](carry-independence.md), [shrinking the carry by full layers](taper.md) and [smooth slope telescoping](smooth-cone-limit.md). None is a lower bound for general ECDLP.

## Verification and reproduction

[The release audit](../zhang_rates/README.md) records two independent kernel checks of Zhang’s archived search proof. The exported statement has an existential time constant. Those checks do not certify the explicit constants in the paper or any new bound here. The full analytic and algorithmic arguments above remain written proofs.

Prepare Lean 4.36.0-rc1, the [pinned Mathlib revision](../zhang_rates/lakefile.toml), Python 3.10 or later and mpmath 1.3.0 for the first suite. From the repository root run

```bash
(cd research/zhang_rates && lake update && lake exe cache get)
bash research/zhang_rates/check.sh
bash research/zhang_next/check.sh
bash research/zhang_round3/check.sh
```

With a toolchain and Mathlib already on PATH and LEAN_PATH, export `CHECK_DIRECT_LEAN=1` first. The recorded checks used that mode. The [latest script](check.sh) compares all outputs with [the transcripts](evidence/). Its Python checks use only the standard library. The source archive replay has [separate instructions](../zhang_rates/README.md#reproduce-the-linked-proof-replay).

| Local evidence | Scope |
|---|---|
| [PairDigits.lean](PairDigits.lean) · [finite tests](check_fractional.py) | Bijection for signed pairs, digit bounds, finite sums and clock comparison. The script tests 742,414 pairs and 5,500 longer blocks and evaluates the limiting coefficient. |
| [Slice.lean](Slice.lean) | Constant-energy selector and injectivity of a difference on finitely supported functions. |
| [Spread.lean](Spread.lean) · [auxiliary](check_spread.py) · [saddle point](check_saddle.py) | Exact rational margins, finite mass and pigeonhole lemmas, sampled product laws and crossing distributions. |
| [DirectCarry.lean](DirectCarry.lean) · [witnesses](check_direct_carry.py) · [interpolation](check_clustered.py) | Local norm and gap identities, finite shell witnesses and a folded polynomial calculation over a ring of characteristic nine. The character proof is written. |
| [Small-characteristic test](test_small_characteristic_reserve.py) | Exact tiny additive models, noncoprime multipliers and centered moments. The geometry is outside this test. |
