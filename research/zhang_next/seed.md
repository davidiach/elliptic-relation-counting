# A smaller deterministic splitting test for the averaged family

The distribution argument in [the concentration note](../zhang_rates/sharp.md) allows a different source of sample bits. Hold a candidate group order fixed and vary the prime field through its short interval. To obtain enough suitable auxiliary primes, spread the small factors of each auxiliary order over several dyadic intervals.

## Result

Use the notation of [the averaged count](../zhang_rates/polynomial.md) and its concentration refinement. Thus $L=\log X$, $l=\log L$, $j=\log l$, $W=l^2/j$, $R=Lj/l$, $D_X=L(j/l)^{3/2}$ and $P=e^W$. Unmarked logs are natural. For a prime field $p\in[X,2X]$ put
$$
 n=3+\lceil\log_2 p\rceil,\quad u=\lceil\log_2 n\rceil,\quad v=\lceil\log_2 u\rceil,
 \quad b_0=\lceil u^2/v\rceil+\lceil u^2/\lfloor v^{3/2}\rfloor\rceil .
$$

There is a deterministic test taking $n^{4+o(1)}$ elementary bit operations **given the group order**. Its accepted orders are supplied with a decomposition into factors of at most $b_0$ bits. For $C_p$ the number of accepted ordinary isomorphism classes,
$$
 \sum_{p\in[X,2X]} C_p=X^2e^{-(1+o(1))R},\qquad
 \#\{p\in[X,2X]:C_p\ge Xe^{-(1+o(1))R}\}\ge Xe^{-O(D_X)}.
$$
The second formula means there exists a uniform vanishing error in the exponent giving the stated field count. The product $TU$ of the trial count and the odd multiplier cutoff is $n^{2+o(1)}$. This is an upper bound on the test and does not include Schoof's point count or solving the resulting smaller problems. The latter retain the polynomial-time consequence under the cited written lemmas of the averaged count, §5. No improvement to the general worst-case exponent follows.

## 1. More small smooth orders near auxiliary primes

We prove there are $\ge P e^{-O(\sqrt{lj})}$ primes $r\in[P,2P]$ with at least
$$
 \sqrt P\exp\{-l-O(l\log(j)/j)\}                                      \tag{1}
$$
distinct even $L$-smooth integers $H$ satisfying $0<r+1-H<\sqrt r$. All implied constants are uniform. These sets enter only the proof.

Put
$$
 h=\left\lceil\frac{W-\log100}{l(1-1/j)}\right\rceil,\qquad
 w=\frac{W-\log100}{h}-\log2,\qquad
 a=\left\lfloor\frac{l}{4j}\right\rfloor .
$$
Choose $h$ independent uniform integers $i_s\in[-a,a]$ and condition on $\sum i_s=0$. The probability of this event is at least $1/(2ah+1)$, since convolution preserves symmetry and unimodality for these centered integer intervals. Indeed the difference of consecutive masses of a convolution with the uniform distribution on $[-a,a]$ is a difference of two endpoint masses divided by $2a+1$, with the required sign. Conditional on the indices choose independent uniform primes $q_s$ in $[y_{i_s},2y_{i_s})$, $y_i=e^w 2^i$. These intervals are disjoint. Uniformly $w_i=\log y_i=l(1+O(1/j))$ and $2y_i\le L$. Thus
$$
 P/(100\cdot2^h)\le M=\prod_s q_s\le P/100.
$$
Adjust $M$ by powers of two and three as in the averaged count, §1, to an even integer $H\in[1.1P,1.8P]$. Removing the factors two and three recovers $M$.

Before conditioning, each prime $q$ has probability $O(l/((2a+1)q))=O(j/q)$ in one draw by the prime number theorem. Each product comes from at most $h!$ ordered lists, even with repetitions. Hence
$$
 \max_H\Pr(H)\le P^{-1}(2ah+1)\,100\, h!\,(C j)^h
 \le P^{-1}\exp\{l+O(l\log(j)/j)\}
$$
for an absolute $C$, since $h=(l/j)(1+O(1/j))$ and $\log h\le j+O(1)$.

For the second moment fix **any** permitted list of indices. Write
$F_i(t)=\mathbb E(q^{-\mathrm i t}\mid q\in[y_i,2y_i))$ for the uniform prime average. The mean-square argument of the concentration note gives, for every bin,
$$
 \int_{-P^{3/4}}^{P^{3/4}} |F_i(t)|^{2h}\,dt\le e^{O(\sqrt{lj})}.
$$
Here are the changes needed because $h$ is common to all bins. Use $A=W$, $D=3j$ and $r_i=\lceil10^5 A\sqrt D/w_i^{3/2}\rceil$. Uniformly the number of primes in the bin exceeds $y_i e^{-D}$, $r_i=o(h)$, $r_iD=O(\sqrt{lj})$ and $D\ge\log A$. For $s=\lceil0.8h\rceil$ one has $s\log(2y_i)=(0.8+o(1))W$, so the length in the integrated-square estimate still exceeds $P^{3/4}$. The factorial bound there uses $\log h\le D$ and the small-value bound uses $h-s\sim0.2h$. The large-value estimate (2) and the separated-set argument there use only $A,D,w_i,r_i$ and are unchanged. This establishes the displayed integral without needing a separate rounding identity for each bin.

The characteristic function of $\log M$ for this fixed list is $\prod_s F_{i_s}(t)$. By Hölder with all exponents $h$, the integral of its squared modulus on the same interval is at most $e^{O(\sqrt{lj})}$. Averaging over the conditional lists preserves this bound by convexity. The Gaussian majorant, adjustment and incidence argument of the concentration note now apply at $Z=P$. In particular the $O(P^{0.95})$ exceptional integers have total mass $o(1)$ by the atom estimate. There are at least $Pe^{-O(\sqrt{lj})}$ primes with incidence mass at least $P^{-1/2}W^{-2}$. Dividing by the maximum atom proves (1).

## 2. Test parameters and the field as seed

Take
$$
 b=\lceil4u^2/v\rceil,\qquad m=2^{\lceil\log_2(3b)\rceil},\qquad
 t=v,\qquad U=2^u,\qquad T=2^{u+\lceil u/\lfloor\sqrt v\rfloor\rceil}.
$$
For small inputs reject if the formulas are undefined, $2tm>n-3$, $T>2^m$ or $2t>T$. These cases disappear for sufficiently large $X$. All parameters can be computed by integer operations. Use Zhang's [polynomial sample generator, §4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/polynomial-blocks.md) on the low $2tm$ bits of **$p$**. Use these bits as the $2t$ binary-field coefficients of a polynomial of degree less than $2t$. Evaluate at the first $T$ distinct elements in binary order and split the low $3b$ bits of each value into three words. With a uniform seed the $T$ triples of $b$-bit words are $2t$-wise independent by Vandermonde interpolation. The generator is deterministic and uniform, since a binary extension of power-of-two degree can be built by successive quadratic extensions using a basis element of absolute trace one at each stage. The trace is nonzero as a polynomial of degree less than the field size, hence some basis element works.

Use [Zhang's paired splitting test, §§1–3](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/pair-sampling.md) on the order with factors two and three stripped, using the same triples on every branch. Shorten both the number of repetitions of the odd multiplier list and the number of final doublings from $2n$ to $b$. Accept exactly when every resulting factor, including the stripped factors as single primes, has at most $b_0$ bits. One is an empty product.

For distinct primes $r,r'$ from (1), a successful triple in the paired argument has probability
$$
 \delta\ge \exp\{-l-O(l\log(j)/j)\}
$$
under uniform sampling. Indeed the fraction of pointed models at $r$ having one of the specified orders and an even-order point is $\gg (\#H-2)/(\sqrt r\log r)$ by [Lenstra, Propositions 1.9(b) and 1.16(a)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf), as explained in the averaged count, §3. The second prime has a positive proportion of odd-order models. Chinese remaindering costs at most a factor eight since $2^b>2rr'$. The shortened lists suffice because every prime divisor of $H$ is at most $L<U$, $H\le1.8P<2^b$, and each odd prime up to $L$ occurs at least once per repetition. Thus the first projection becomes a point of nontrivial two-power order after the odd list and vanishes after the doublings. The second projection always has odd order. A common sequence of group-law branches is impossible, including when the second projection has already vanished.

For one fixed pair, the centered $2t$-th moment bound from the averaged count now gives
$$
 \Pr(\text{no success})\le t(2t)^{2t}(T\delta)^{-t}
 \le \exp(-\Omega(l\sqrt j)).
$$
Indeed $t\asymp j$ and $\log(T\delta)\gg l/\sqrt j$ since $\log(j)/j=o(1/\sqrt j)$. At most $k^2\le L^2$ pairs are needed per candidate order in the outer construction.

Specifically take $k=\lfloor (L-\log100)/(W+\log2)\rfloor$ distinct primes from (1), and adjust their product by powers of two and three into $[1.1X,1.8X]$. The increase in the bound $b_0$ over its first term ensures $b_0\log 2>W+\log2$ for all sufficiently large $X$, uniformly on this interval of fields. After stripping two and three the remaining part of such an order is squarefree. Whenever all pairs separate, each remaining block is one of the chosen primes and passes the bit-length check.

Fix this order $N$. Count failures over **all integers** in $(N,N+\sqrt N-3)$ for the prospective value of $p$. There are at most two bit lengths, each on one subinterval. Each complete period of $2^{2tm}$ consecutive integers visits every seed once. The combined count of failures is therefore
$$
 O(\sqrt X\,L^2 e^{-\Omega(l\sqrt j)}+2^{O(l^2)})=o(\sqrt X/L).
$$
This uses $tm=O(l^2)$ and takes the union over pairs before bounding the incomplete periods. No distribution of primes in residue classes is required. For each nonexceptional $N$ the available primes number $\gg\sqrt X/L$. Discard the failed incidences before applying Cauchy–Schwarz in the outer use of the concentration note. The total incidence mass retains its lower bound up to constants, and the second moment cannot increase. The optional high multiplicative-order restriction of the averaged count, §4, can also be retained. The outer atom bound, class conversion and upper bound in the concentration note are unchanged. This proves the claimed counts.

## 3. Bit cost and branch consistency

Here is a sequential accounting for the splitting test. At a comparison on a modulus $D$, take the gcd of the quantity tested with $D$. A proper nontrivial gcd $g$ gives the two factors $g,D/g$. Copy the current computation to both, reducing all saved residues, and **retry the comparison** there. This includes all denominator checks. If the quantity is a unit or zero, take the indicated branch. A failed model check or an invalid trial is discarded on that branch only. A retried comparison can split again when prime powers overlap. All previous unit and zero decisions descend to both children even in that case, as do the modular identities for inverses. Thus the state over each child agrees with the projection of all tests previously completed along this path. This assertion concerns the modular operations between splits, with each preceding split replaced by its induced zero or unit decision once the retry succeeds. Every split is checked by exact division. In particular a pair receiving a successful triple cannot survive together in a terminal factor, even if an earlier split only removed an unrelated factor.

One can process one triple at a time, carrying only the current point, the model and the constant number of registers needed for a binary multiplication, with counters and sample data of $(\log n)^{O(1)}$ bits. Each trial has at most $U(\log n)^{O(1)}$ elementary modular operations on a path, since $b$ and $\log U$ are polylogarithmic. The number of proper splits in the entire process is $O(n)$ because the product of the leaf moduli is bounded by the initial order. Excluding retries that immediately split, the moduli visited at any one operation depth of a trial across branches have product at most the initial order. Its bit length is $O(n)$ by Hasse. Thus their bit lengths sum to $O(n)$ and their squares sum to $O(n^2)$. With elementary multiplication, reduction and extended gcd this costs $n^{2+o(1)}$ per depth. Splitting, retrying and projecting the state cost at most an additional $n^{3+o(1)}$ across all trials. Sequential scans can stream the independent states into the next list at each depth. Copying counters and trial data along the way is covered by the same estimate. Constructing the tower and evaluating each sample require $(\log n)^{O(1)}$ operations per sample. For instance, retries at a fixed depth can use a separate stack of states, processing one split at a time until both children have completed the comparison. A stack push, pop or state reduction at a split takes at most $n^{2+o(1)}$ elementary bits of work. The total deterministic multitape bit cost given the order is bounded by
$$
 (TU)n^{2+o(1)}+n^{3+o(1)}=n^{4+o(1)}.
$$

**Fast arithmetic variant.** Under the standard quasi-linear bit bounds for multiplication, division with remainder and extended gcd, the same accounting gives $n^{3+o(1)}$ bit operations. Indeed for an $s$-bit modulus these operations take $(s+1)n^{o(1)}$ time with $s=O(n)$, allowing polylogarithmic sample overhead. Summing over the moduli at a depth therefore costs $n^{1+o(1)}$, while the additional $O(n)$ splits and state transfers cost $n^{2+o(1)}$ in total. See [Brent and Zimmermann, *Modern Computer Arithmetic*, §§1.3–1.6 and §2.5](https://members.loria.fr/PZimmermann/mca/mca-cup-0.5.5.pdf) for divide-and-conquer arithmetic and the $O(M(s)\log(s+2))$ gcd and inversion bound in terms of multiplication cost $M(s)$. Either version is solely a bound on testing and providing the decomposition.
