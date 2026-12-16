# Concentration and a matching count for the polynomial-time test

This extends [the averaged count](polynomial.md). We use its definitions, parameters and dependencies. The counts are for prime fields. The algorithmic inference still relies on Zhang's written short-annihilator corollary.

Use the same splitting test and sampling width $b$ as before. Tighten only the acceptance threshold to a maximum block length of

$$
 b_0=\lceil u^2/v\rceil+\lceil u^2/\lfloor v^{3/2}\rfloor\rceil.
$$

For sufficiently large $X$, uniformly on $p\in[X,2X]$ this satisfies $b_0\log 2=(1+o(1))W$ and $b_0\log 2> W+\log 2$. Indeed $u=(l+O(1))/\log 2$, $v=(j+O(1))/\log2$ and the relative increase of order $1/\sqrt v$ dominates the rounding error $O(1/j)$.

**Result.** Write $C_p$ for the number of accepted ordinary classes at $p$ and $D_X=L(j/l)^{3/2}=o(R)$. Then

$$
 \sum_{X\le p\le2X} C_p=X^2\exp(-(1+o(1))R).
$$

Moreover, at least $X\exp(-O(D_X))$ primes in the interval each satisfy $C_p\ge X\exp(-(1+o(1))R)$. The upper bound on the total applies to any test requiring a decomposition of $N$ into blocks of at most $b_0$ bits. This is a count at a particular size threshold. It imposes no lower bound on algorithms of other types.

## A mean-square estimate for products of primes

Here we adapt the large-value argument of [Zhang, Four-sevenths, §§3–4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/four-sevenths.md) to a sparse set of eligible primes. We can tolerate an exponential loss in a second moment as long as it is subleading on the scale of the class count. This avoids requiring a pointwise asymptotic in most intervals.

Let $A=\log Z$, $y=e^w$, $w=o(A)$ and $\log A\le D=o(w)$. Suppose $\mathcal Q\subseteq[y,2y]$ has at least $y\exp(-D)$ primes. Take

$$
 h=\left\lfloor\frac{A-\log100}{w+\log 2}\right\rfloor,\qquad
 r=\left\lceil 10^5 A\sqrt D/w^{3/2}\right\rceil,\qquad
 F(t)=\frac1{|\mathcal Q|}\sum_{p\in\mathcal Q}p^{-it}.
$$

Since $r/h=o(1)$, we may assume $r<h$. Pick $h$ primes independently from $\mathcal Q$, with replacement. Let $M$ be the product and $N=c(M)M$ its adjustment into $[1.1Z,1.8Z]$ by powers of two and three as in the averaged count. For $Z\le a\le2Z$ an integer put $B_a=\Pr(|a-N|\le 2\sqrt Z)$. Then

$$
 \sum_{Z\le a\le 2Z}B_a^2\le\exp(O(rD)).                       \tag{1}
$$

To see this, first bound $\int_{-T}^T|F(t)|^{2h}dt$ with $T=Z^{3/4}$. For any $1\le s\le h$, let $\nu_m$ denote the mass of integer $m$ under the product of $s$ primes and $H=\lfloor (2y)^s\rfloor$. Unique factorization gives $H\max_m\nu_m\le Hs!|\mathcal Q|^{-s}\le\exp(3sD)$. With $s=\lceil 0.8h\rceil$, $H>T$ eventually. Integration of the expanded square and $|\log(m/n)|\ge |m-n|/H$ give

$$
 \int_{-T}^T |F(t)|^{2s}dt\ll(T+H\log(2H))\max_m\nu_m\le \exp(5hD).
$$

Thus where $|F|\le e^{-40D}$ the integral of $|F|^{2h}$ is at most one for large $Z$.

For larger values use $s=r$ and its corresponding $H$. For $e^{1000rD}\le |v|\le 2T$ we have

$$
  H^{-1}\left|\sum_{m\le H}m^{iv}\right|\le e^{-800rD}.           \tag{2}
$$

For $|v|\le\sqrt H$, compare with the integral, giving $O(|v|^{-1}+(1+|v|)\log H/H)$. Otherwise discard $m\le H^{1/4}$ and split into dyadic intervals with bases $M'\ge H^{1/4}/2$. On one such interval with $|v|<M'$ the monotone phase increments $|v|\log(1+1/m)$ are between $|v|/(3M')$ and one, giving $O(M'/|v|)$ by summation by parts. When $|v|\ge M'$, [Ford, Theorem 2](https://arxiv.org/pdf/1910.08209#page=4), taking the shift to zero, gives the bound

$$
9.463 M'\exp\left(-\frac{(\log M')^3}{133.66(\log|v|)^2}\right).
$$

The saving in the exponential is at least $(rw)^3/(10^5A^2)\ge10^5 rD$. Sum the geometric lengths and use $rD=o(\log H)$ to obtain (2).

Choose a maximal $e^{1000rD}$-separated set $t_1,\ldots,t_J$ in $[-T,T]$ with $|F(t_i)|>e^{-40D}$. The normalized vectors $(m^{it_i}/\sqrt H)_{m\le H}$ have Gram norm at most $1+Je^{-800rD}$ by (2). Take inner products with $(\sqrt H\nu_m)_{m\le H}$, of squared norm at most $e^{3rD}$. Then

$$
  Je^{-80rD}\le\sum_i|F(t_i)|^{2r}\le e^{3rD}(1+Je^{-800rD}).
$$

Consequently $J\le2e^{83rD}$. Covering by the corresponding intervals bounds the large-value set by $e^{O(rD)}$ in measure, proving the integral estimate.

Let $M'$ now denote an independent copy of $M$. A Gaussian majorant and Fourier inversion give

$$
\Pr\bigl(|\log(M/M')|\le 8/\sqrt Z\bigr)
 \ll Z^{-1/2}\int_{\mathbb R}|F(t)|^{2h}e^{-c t^2/Z}\,dt
 \le Z^{-1/2}e^{O(rD)}
$$

for some fixed $c>0$, because the tail beyond $T$ is negligible. For any one fixed multiplier $c(M)$, expanding $\sum_a B_a^2$ restricted to that multiplier costs at most $5\sqrt Z$ times this probability. Indeed a common $a$ forces the adjusted products to lie within $4\sqrt Z$, hence their log difference is at most $8/\sqrt Z$, and there are at most $5\sqrt Z$ possible $a$. There are $O(A)$ multipliers. Cauchy–Schwarz when summing over them costs at most $O(A^2)$ including their count, absorbed by $e^{O(rD)}$. This proves (1).

## Passing from mass to fields

Suppose the largest atom of $N$ is $Z^{-1+o(1)}$ or smaller, and delete arbitrary tuples of total mass $o(1)$. For the remaining subprobability measure sum over primes $p\in[Z,2Z]$ the incidence masses

$$
 J_p=\Pr(\text{retained and }N<p<N+\sqrt N-3).
$$

By §1 of the averaged count, $\sum_p J_p\gg\sqrt Z/A$. In fact the $O(Z^{0.95})$ exceptional integers carry mass $o(1)$. Those $p$ with $J_p<Z^{-1/2}A^{-2}$ contribute at most $2\sqrt Z/A^2$. Since $J_p\le B_p$, Cauchy–Schwarz and (1) show that at least $Z e^{-O(rD)}$ primes exceed this threshold.

**Inner use.** Take $Z=P=e^W$, $y=L/2$ and all primes in $[y,2y]$. With $D=3j$ the hypotheses hold by the prime number theorem, and $rD=O(\sqrt{lj})$. Repeated primes have probability $o(1)$ and may be deleted. Each adjusted atom has mass at most $h!|\mathcal Q|^{-h}\le P^{-1} e^{(3+o(1))l}$. Indeed $hw\ge W-w-O(h)$ and $h\sim l/j$, while $\log h\sim\log\log y\sim j$. There are therefore at least $P e^{-O(\sqrt{lj})}$ eligible primes as in §2 of the averaged count. Each has at least $P^{1/2}L^{-6}$ admissible even orders after dividing its incidence mass by the maximum atom bound.

**Outer use.** Take $Z=X$, $y=P$, and all eligible primes just obtained. We may set $D=l$ because $\sqrt{lj}=o(l)$. Then $rD=O(D_X)$ and $h=k$. By unique removal of the adjustment, the maximum adjusted atom is at most

$$
 k!P^{-k}\exp(O(k\sqrt{lj}))\le X^{-1}\exp((1+o(1))R).
$$

Here $L-kW=O(k+W)=o(R)$ and $k\log k\sim R$. Repeated primes again have mass $o(1)$. The seed misses for either possible field bit length from §3 of the averaged count also have mass $o(1)$ by the maximum atom bound. Every retained candidate decomposes into the specified large primes and individual small factors, so it passes the tightened threshold. At least $X\exp(-O(D_X))$ primes each have $\sqrt X\exp(-(1+o(1))R)$ or more central orders. Lenstra's lower bound from §4 gives the promised class lower bounds, since $D_X=o(R)$.

## Matching upper bound

Every accepted order is $e^{W_1}$-smooth, with $W_1=\max_{p\in[X,2X]} b_0\log2\sim W$. Set $\sigma=\log(L/W)/W_1=o(1)$. Rankin's bound on the number of such orders up to $3X$ is

$$
 (3X)^{1-\sigma}\prod_{p\le e^{W_1}}(1-p^{-1+\sigma})^{-1}
 \le X\exp(-(1+o(1))R).
$$

The logarithm of the product is $O((L/W)\log W_1)=o(R)$ by partial summation from the prime number theorem. Also $\sigma L\sim R$. Any order is compatible with $O(\sqrt X)$ primes by Hasse, and at each such prime [Lenstra, Proposition 1.9(a)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=10) bounds the classes at this order by $O(\sqrt X L l^2)$ after allowing the bounded automorphism factor. This proves the matching upper bound on the aggregate.
