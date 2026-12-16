# An averaged polynomial-time subfamily over prime fields

**Research note, 16 December 2026.** The count below uses classical prime distribution estimates without RH or a fixed zero-free strip. The algorithmic corollary assumes Zhang's written uniform bound for a short annihilator. The Lean proof replay for a full field-size clock does not certify that extra bound.

## Claim and scope

Put $L=\log X$, $l=\log L$, $j=\log l$, $W=l^2/j$ and $R=Lj/l$, with natural logarithms. For every sufficiently large $X$, a fixed deterministic polynomial-time test accepts at least

$$
X^2\exp(-10R)
$$

pairs $(p,[E])$ of a prime $p\in[X,2X]$ and an ordinary elliptic curve up to $\mathbb F_p$-isomorphism. The test only needs the curve and the field. Its acceptance supplies a factorization of the rational group order into integer blocks of $O(l^2/j)$ bits each. Primality of the blocks is unnecessary.

In particular, at least $X\exp(-12R)=X^{1-o(1)}$ different primes in this interval each have at least $X\exp(-12R)$ accepted classes. Indeed there are at most $2X$ candidate primes and $O(X)$ classes per prime, the latter by the bounded number of twists for each $j$-invariant in characteristic above three. The two sets of pairs excluded by these thresholds contribute at most $O(X^2\exp(-12R))$.

The lower bound can use orders having $k\sim L/W$ distinct prime divisors $r\in[e^W,2e^W]$, whose product is $X^{1-o(1)}$. These exceed every fixed power of the input bit length. For any fixed $\epsilon>0$, one may also require $\operatorname{ord}_r(p)>r^{1-\epsilon}$ simultaneously for all these primes. This is a property of the counted subfamily, with no extra check required.

Assuming the short-annihilator corollary cited below, the least logarithm or the absence of a solution on every accepted curve can be determined in deterministic polynomial bit time for **all** pairs of points. This restricted result leaves arbitrary large prime-order groups untreated. The field count allows a vanishing fraction of fields. It is weaker in distribution than Zhang's almost-all-fields conclusion under his additional zeta hypothesis.

## 1. Count from the order side

We use a single consequence of the prime number theorem in almost all short intervals. Given large $Z$, apart from $O(Z^{0.95})$ integers $h\in[1.1Z,1.8Z]$, there are $\gg\sqrt Z/\log Z$ primes $r$ in

$$
h<r<h+\sqrt h-3.
$$

For details, [Gafni and Tao, (1.4), Theorem 1.2 and Table 1](https://arxiv.org/pdf/2505.24017) imply $\mu(1/2)\le0.9$. In (1.7) take $\varepsilon=0.05$. The tabulated bounds give $A(\sigma)\le 3$ throughout and $A(\sigma)\le 1.9$ for $\sigma\ge0.8$. Thus only $\sigma<0.8$ can enter, and the second-moment expression is at most $(1+\sigma)/2\le0.9$. The exceptional-set definition applies to real starting points. Shifting a start by at most one changes the von Mangoldt sum by $O(\log Z)$, so an integer with a deficit of half the main term yields a fixed-length exceptional interval. These intervals can be taken disjoint. Squares contribute $O(\log Z)$ in the interval, and higher powers contribute $O(Z^{1/3}\log^2 Z)$ even on the whole dyadic range. Removing a bounded number of endpoints preserves the lower bound. For each such incidence we have $0<r+1-h<\sqrt r$.

For later use, any positive integer $D\le Z/100$ may be multiplied by $2^a3^b$ with $a\ge1$ and $b\in\{0,1\}$ to lie in $[1.1Z,1.8Z]$. Consecutive allowed multipliers above 4 have ratios at most $3/2<1.8/1.1$. If all original products are coprime to six, removing the two small primes recovers the original product exactly.

## 2. A supply of auxiliary primes

Let $P=\exp W$ and $s=\lfloor (W-\log100)/l\rfloor$. Choose $s$ distinct primes in $[L/2,L]$ and adjust the product into $[1.1P,1.8P]$ as in §1. The resulting integers $h$ are even and $L$-smooth. There are at least $L/(3l)$ primes to choose from by the prime number theorem. The elementary inequality $\binom{m}{s}\ge(m/s)^s$ gives at least

$$
\exp\{s(l-\log(3ls))\}\ge P L^{-4}
$$

distinct $h$, because $sl\ge W-l-\log100$ and $s\log(3ls)\sim2l$. The exceptional count $O(P^{0.95})$ is negligible. Section 1 now supplies at least $P^{3/2}L^{-5}$ incidences $(h,r)$ with $P\le r\le2P$ prime. A fixed $r$ occurs at most $3\sqrt P$ times. Those with fewer than $\sqrt P L^{-6}$ incidences contribute at most $2P^{3/2}L^{-6}$ altogether. There are therefore at least $PL^{-6}$ primes $r$ with at least $\sqrt P L^{-6}$ even $L$-smooth integers satisfying $|h-r-1|<\sqrt r$. Call these primes eligible. Eligibility is used only in the count.

## 3. Group orders and the deterministic test

Take $k=\lfloor(L-\log100)/(W+\log2)\rfloor$. Choose $k$ distinct eligible primes and scale their product into $[1.1X,1.8X]$ as in §1. This gives at least

$$
\exp(k(W-6l-\log k))\ge X\exp(-8kl)
$$

distinct orders $N$, since $L-kW=O(k+W)=o(kl)$ and $\log k\sim l$. The large-prime product has logarithm at least $kW=L-o(L)$.

Use [Zhang's paired separation argument](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/pair-sampling.md) and [the higher-moment seed construction, §4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/polynomial-blocks.md). Here are the parameters and the needed guarantees, including how the averaging changes the seed count.

Compute $N$ by [Schoof's point-counting theorem](https://doi.org/10.1090/S0025-5718-1985-0777280-6). Put $n=3+\lceil\log_2 p\rceil$, $u=\lceil\log_2 n\rceil$, $v=\lceil\log_2 u\rceil$, and take

$$
 b=\lceil 4u^2/v\rceil,\quad m=2^{\lceil\log_2(3b)\rceil},\quad
 t=\lfloor n/(8m)\rfloor,\quad U=T=2^{10000u}.
$$

Strip factors 2 and 3 into individual blocks. Apply the cited splitting test to the rest with the original $N$ as seed, always reusing the same table after a split. Accept exactly when every final block is at most $b$ bits long. For small inputs with $t=0$ or $T>2^m$, reject. We have $b\log 2\sim 4W$, $3b\le m<6b$, $k/300\le t\le k$ eventually, and $2tm\le n/4$. The uniform costs of the test are $TU n^{O(1)}=n^{O(1)}$ bit operations. The degree is very large.

For clarity, fix two distinct eligible primes $r,r'$. A uniform triple for a single position gives the separation event of the paired argument with probability $\delta\ge L^{-8}$. Indeed [Lenstra, Propositions 1.9(b) and 1.16(a)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf) give a fraction $\gg L^{-6}/\log r$ of pointed models over $\mathbb F_r$ with these auxiliary orders. At least half the points have even order. Over $\mathbb F_{r'}$, a positive fraction of pointed models have odd group order by counting irreducible monic cubics. The two conditions combine by CRT, and reduction of three uniform $b$-bit words costs a factor of at most eight since $2^b>2rr'$. This gives the claimed bound because $\log r=O(l^2)$ and $U>L$. In Zhang's test the odd multiples remove the odd part on the first component and preserve odd order on the second. Subsequent doublings force a branch discrepancy. Thus a successful position precludes a final leaf containing both primes, even when an earlier split separated a third factor.

As the low $2tm$ bits of $N$ range uniformly, evaluations at $T$ different arguments of a polynomial of degree less than $2t$ with these bits as coefficients over $\mathbb F_{2^m}$ give $2t$-wise independent samples by Vandermonde interpolation. Projecting each value to $3b$ bits retains this independence. With $Z_*$ the number of successes, expanding the centered $2t$-th moment leaves only indices appearing at least twice. With $a\le t$ distinct indices there are at most $T^a a^{2t}$ terms, each bounded in expectation by $\delta^a$. Hence

$$
\Pr(Z_*=0)\le t(2t)^{2t}(T\delta)^{-t}\le \exp(-30kl)
$$

for sufficiently large $X$. Here $\log(T\delta)\ge (9992+o(1))l$ and $\log(2t)\sim l$.

For fixed $n$, multiples of $rr'$ cycle uniformly through these seeds because $rr'$ is odd. Over the entire integer interval $[X,2X]$, summing complete periods and one remainder over pairs bounds the number missed by

$$
 O(X\exp(-30kl)+P^2 2^{n/4}).
$$

We used $\sum_{P\le r\le 2P}1/r=O(1)$. There are at most two possible $n$ values across prime fields in this range. Discard misses for either value **before** choosing the field. The total discarded is $o(X\exp(-8kl))$. This counting step never assumes the smooth products have random low bits. All remaining candidate orders pass because the unstripped part is squarefree and each of its prime factors has fewer than $b$ bits.

## 4. Counting ordinary classes

Apply §1 a second time with $Z=X$ and $h=N$. After removing $O(X^{0.95})$ exceptional orders, each retained order occurs for $\gg\sqrt X/L$ prime fields in the central Hasse range with $0<p+1-N<\sqrt p$. These traces are ordinary.

For the optional multiplicative-order condition, the fraction of nonzero residues of order at most $r^{1-\epsilon}$ modulo $r$ is at most $r^{1-\epsilon}\tau(r-1)/(r-1)=r^{-\epsilon+o(1)}$ by cyclicity and the elementary divisor bound. The latter follows by bounding each prime-power divisor count $a+1$ by $s^{\eta a}$ for all sufficiently large primes $s$, then using a constant multiple of that bound for each of the finitely many remaining primes, for arbitrary $\eta>0$. Each residue occurs $O(\sqrt X/r+1)$ times in the interval for $p$. Summing over $k$ primes excludes $o(\sqrt X/L)$ integers since $W/l\to\infty$. This preserves the incidence bound.

Finally, if $S_p$ is the resulting set of orders at a fixed $p$, Lenstra's Proposition 1.9(b) supplies at least $c(|S_p|-2)\sqrt p/\log p$ classes, since unweighted counts dominate automorphism-weighted ones. Summing loses $O(X)$ incidences to the two exceptions per field, negligible against $\gg X^{3/2}\exp(-8kl)/L$. Thus the class count is $\gg X^2\exp(-8kl)/L^2\ge X^2\exp(-10R)$, as $kl\sim R$.

## 5. What follows for the discrete logarithm

The additional input is [Zhang's short-annihilator corollary](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/orders.tex), in the form $n^{O(1)}2^{O(\sqrt{b\log(2b)})}$ for an annihilator of at most $b$ bits. This is polynomial here since $b\log(2b)=O(u^2)$. For a product $AB$ annihilating both points, first solve for the least representative $x$ on $[B]P_0,[B]Q_0$ with annihilator $A$, together with the actual base order $r_1$ there. The latter follows also by solving for the negative base and adding one. Every original solution has the form $x+r_1 z$. The new problem with points $[r_1]P_0,Q_0-[x]P_0$ has annihilator $B$. The least nonnegative representative is preserved since $0\le x<r_1$. Applying this reduction from [Zhang's block argument](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/cyclotomic-blocks.md) one block at a time takes $O(n)$ calls. No assumption of coprimality is necessary.

The contribution here is the two applications of the prime-interval estimate, reversing which variable is fixed in each count. Zhang's [nested construction](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/nested-blocks.md) gives a stronger distribution over fields for a slower time bound. The averaging here supplies too few eligible primes to apply the same discard argument to obtain an almost-all-fields assertion. This note gives no improvement to the general worst-case exponent.
