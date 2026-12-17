# Two independent jumps inside a single quotient branch

The [short-axis formula, §§7–9](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/new-support.md)
replaces each long index by shorter ones and pays for two affine interval tests.
The following observation locates a full product of independent jumps in one of the resulting branches, even with the total energy cutoff. It concerns a pointwise approximation of the selector. A different identity for the summed coefficients could bypass this obstruction.

Let $B\ge 3$, $Y=B^g$, $d\ge1$, $Y\ge 4$, $K\ge4Y^2$, and $Y\le D_i\le3Y+1$ for each of $d$ quotients. Put $h=\lfloor g/2\rfloor$, $X=B^h$, $L=\lfloor X/(128d)\rfloor$ and assume $L\ge1$ and $h<g$. Set $H_i=3K/D_i$ and $\lambda_i=X^2/H_i$.
Fix the middle slope branch from $\lambda_i$ to $B^2\lambda_i$ in every quotient, with ordinary theta index $l_i=0$. On $j_i\ge1,k_i>0$ its selector is

$$
1_{1\le s_i<D_i}\left(1_{2j_i+1\ge\lambda_i k_i}
                       -1_{2j_i+1\ge B^2\lambda_i k_i}\right).
$$

**Claim.** On an integer affine copy of $[-L,L-1]^{2d}$ the product of those selectors equals the positive orthant indicator. Every nonzero term there has total energy at most $K$.

Choose an odd $a$ between $X/(16d)$ and $X/(8d)$. Such an integer exists since the interval has length at least eight. Take

$$
j_i=(a-1)/2,\qquad m_i=\lfloor a/\lambda_i\rfloor,\qquad
s_i=1+u_i,\qquad k_i=m_i-v_i .
$$

Since $H_i\ge3Y$ and $X^2\le Y$, one has $m_i\ge3a-1$ and $L\le a/8$. Thus $k_i\ge m_i-L+1>(m_i+1)/B^2>a/(B^2\lambda_i)$. The second slope test vanishes throughout the box. The first is equivalent to $k_i\le m_i$, or $v_i\ge0$. The residue test is equivalent to $u_i\ge0$ since $s_i\le L<D_i$. On the positive orthant the energy obeys

$$
0\le (s_i+D_i j_i)k_i\le D_i (j_i+1)m_i
  \le 3K a^2/X^2\le 3K/(64d^2).
$$

Summing proves the claim. In fact, even outside the orthant the branch integers obey $0<s_i+D_i j_i\le D_i(j_i+1)$ and $0<k_i\le2m_i$, so the **whole** test box stays within the energy budget. The inactive part still matters for pointwise approximation of the selector.

## Consequence for scale groups

Take $d\sim c\sqrt{n/\log_2 n}$ for fixed $c>0$, $g\to\infty$, and $\log Y=\Theta(\sqrt{n\log n})$. Then $\log L\sim(\log Y)/2$. Suppose a sum of $N$ groups approximates this product uniformly on the box. Require the hypotheses of [Zhang's global-window lower bound, §1, Proposition 1](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/global-windows.md) in the displayed $u_i,v_i$ coordinates. In particular use the local analyticity and Gaussian decay requirements there, a common polynomial budget $P$ with $2d\log_2(16P)\le P$, and pointwise error at most $1/(4(16P)^{2d})$. For large $n$, $L\ge4P$. Application in dimension $2d$ gives

$$
N\ge \left(1+\left\lfloor\log_{2P^{12}+1}(L/(4P))\right\rfloor\right)^{2d}
   \ge n^{(1-o(1))d}.
$$

Thus within that model, one cannot count just $n^{(1/2+o(1))d}$ groups by combining the two interval tests directly, even inside a single middle slope branch. This does not lower-bound other decompositions, nonlocal evaluation schemes, or the cost of obtaining the final sum alone. In particular, it does not exclude cancellation across congruent representatives, between slope branches, or between terms at common energy.
