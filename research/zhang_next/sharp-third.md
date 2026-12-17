# How many curves pass a one-third time test?

**Research note, 16 December 2026.** This is a written argument. The local formal checks cover specific arithmetic in the proof. Neither the distribution theorem nor the full discrete logarithm algorithm has been formalized here.

## Statement

Let $q=p^a\in[X,2X]$ for $a=1,2$ separately, and use natural logarithms. Write
$$
 L=\log X,\quad l=\log L,\quad
 W=L^{7/12}l^{5/12},\quad V=L^{1/3}l^{2/3},\quad
 S=L^{5/12}l^{7/12},\quad H=V^2/W=L^{1/12}l^{11/12}.
$$
Set $n=3+\lceil\log_2 q\rceil$, $u=\lceil\log_2 n\rceil$, and
$$
 b_0=\lceil n^{7/12}u^{5/12}\rceil .
$$
Thus $b_0\log 2\sim W$. A deterministic test decomposes the order into integer factors and accepts if they all have bit length at most $b_0$. Let $C_q$ count the accepted ordinary elliptic curve isomorphism classes over $\mathbb F_q$. Let $D_q$ count **all** ordinary classes admitting any such decomposition, whether or not the test finds it.

**Claim.** Outside a set of $O(X^{1/a}\exp(-cH))$ field sizes for some absolute $c>0$,
$$
 C_q,\ D_q\ =\ q\exp\left(-\left(\frac5{12}+o(1)\right)S\right).                 \tag{1}
$$
This notation means each quantity has that asymptotic on the logarithmic loss scale. In particular $C_q/D_q$ need not tend to one. The accepted fraction of all classes tends to zero among these fields. The matching upper bound is for this block-size constraint alone. It does not bound the number of inputs solvable by some other algorithm.

Using the [written short-annihilator corollary](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/orders.tex) and [noncoprime block reduction](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/cyclotomic-blocks.md), testing and solving on accepted curves take deterministic $\exp((6.5+o(1))V)$ bit time as an upper bound and polynomial workspace. This holds even for accepted curves in the exceptional fields. The constant includes slack in the auxiliary moment estimate. The algorithm receives no factorization and makes no complexity claim here on rejection beyond the cost of the test.

[Zhang’s nested construction, §§2–4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/nested-blocks.md) already gives a one-third time bound on $q\exp(-O(S))$ classes outside $O(X^{1/a}L^{-40})$ fields. It also gives a smaller time exponent $16/49$ with a different coverage guarantee. The changes here are a matching loss constant at a **specified normalized block cap**, a smaller exceptional set, and an explicit time coefficient of 6.5. No inference of a larger class count than every previous test with a different cap is warranted. The proof uses no zeta zero-free strip conjecture.

## 1. Spreading prime factors without losing the Fourier bounds

For sufficiently large $X$ put
$$
 k=\left\lceil\frac{L-\log 2}{(1-4/l)W}\right\rceil,\quad
 w=(L-\log 2)/k,\quad j=\lfloor k/l^3\rfloor,\quad h=k-j,\quad
 m=\lfloor w/(4l)\rfloor .
$$
We count candidate orders $N=2\prod_{i=1}^k d_i$. For the first $h$ positions choose independent uniform bin labels $s_i\in[-m,m]\cap\mathbb Z$, then condition on $\sum s_i=0$. The event has probability at least $(2hm+1)^{-1}$ by symmetry and unimodality of the convolution. Indeed convolving with a uniform interval preserves symmetry, and the difference of masses at $a,a+1$ for $a\ge0$ is proportional to the previous mass at $a-m$ minus that at $a+m+1$.

Write $w_s=w+3s$. Given a label, sample uniformly among primes with log offsets from $w_s$ in $[-1,-1/2]$ or in $[1/2,1]$, mixing these two laws so the mean offset is zero. The prime number theorem on fixed-ratio intervals bounds the conditional probability of each prime by $O(w e^{-w_s})$. The bins are disjoint. Before conditioning on the label sum, every prime $r$ therefore has mass $O(l/r)$. For any fixed label list, draw the primes independently.

The sum $Z$ of the $h$ log offsets has mean zero and variance at most $h$ even under conditioning. There exists $|z_0|\le 2\sqrt k$ with $\Pr(|Z-z_0|\le\sqrt j)\gg\sqrt{j/k}$ by Chebyshev and subdivision. Let $\mu=2\log2-1$ and $M=\lfloor\exp(w-\mu-z_0/j)\rfloor$. For the last $j$ positions take independent uniform integers in $(M,2M]$. Here $z_0/j=o(1)$ and $\log M=w+O(1)$. Every factor in either portion is at most $\exp((1-2/l)W)$ for large $X$.

For a fixed bin $s$ let $A_s(t)$ be the expectation of $e^{-it(\log d-w_s)}$ in that bin. Let $A(t)$ be the characteristic function of $Z$ in the conditioned law. Since the bin displacements sum to zero, $Z$ is exactly the total log displacement from $hw$. We have
$$
 |A(t)|\le \mathbb E\prod_{i=1}^h |A_{s_i}(t)|\le\max_s |A_s(t)|^h .           \tag{2}
$$
The last inequality permits a union over only $2m+1$ bins. No independence of the conditioned labels is needed.

Write $B(t)$ for the transform of $\log(d/M)$ at an integer position and $b(t)$ for its continuous analogue from $U$ uniform on $[1,2]$. In both laws keep the fixed translation $j\log(M/e^w)$. The continuous comparison density of $\log(N/X)$ is $\gg k^{-1/2}$ throughout $[0,\log 2+1/10]$. Indeed the centered sum of $j$ copies of $\log U$ has density $\gg j^{-1/2}$ on $[-3\sqrt j,3\sqrt j]$, by the elementary Fourier local limit argument in [Four-sevenths, §1](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/four-sevenths.md). The shift $j(\log M-w+\mu)=-z_0+O(j/M)$ places the specified mass of $Z$ in that range.

## 2. A mean-square estimate with room for deletions

Fix a nonnegative smooth function $\psi$ of integral one supported in $(1,2)$ and set $\eta=(64\sqrt X)^{-1}$. Let $F(z)$ be the expectation of $\eta^{-1}\psi((\log(N/X)-z)/\eta)$ and $G$ its continuous comparison. We claim
$$
 \int |F-G|^2\,dz\ll \exp(-c_1H).                                         \tag{3}
$$
Plancherel gives the integral of $|\widehat\psi(-\eta t)|^2 |A(t)|^2 |B(t)^j-b(t)^j|^2$ divided by $2\pi$. For $|t|>X^{7/10}$ ten integrations by parts give $O(X^{-3})$. For $|t|\le\exp(H)$ the Riemann sum error is $O((1+|t|)/M)$ at one position. Telescoping the powers gives an integrated bound $O(j^2 e^{3H}/M^2)$.

In the intervening range first consider $\max_s |A_s|\le L^{-200}$. Put $h_0=\lceil0.75k\rceil$. Uniformly for every bin,
$$
 \int_{-X^{7/10}}^{X^{7/10}}|A_s(t)|^{2h_0}\,dt\le\exp(3kl).
$$
Indeed $h_0w_s=(0.75+o(1))L$. An $h_0$-fold product is at most $R=\lfloor e^{h_0(w_s+1)}\rfloor$ with maximum mass at most $h_0!(Cw e^{-w_s})^{h_0}$ by unique factorization. Integrating the expanded square and bounding the off-diagonal kernel by $2R/|a-b|$ gives the claim. By (2) we can sum this estimate over bins and gain $L^{-400(h-h_0)}$, so the contribution is $\exp(-\Omega(kl))$.

The other frequencies have measure at most
$$
 (2m+1)\exp(O((1+L\sqrt l/w^{3/2})l)) .
$$
This follows bin by bin from [Four-sevenths, §3](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/four-sevenths.md), with $r_s=\lceil10^5 L\sqrt l/w_s^{3/2}\rceil$. Its product-mass and separated-vector proof uses only the bin width, the prime atom bound and $w_s\sim w$. For the integer factors the estimate of §2 there, derived from [Ford](https://arxiv.org/pdf/1910.08209), gives $|B|\le\exp(-10^{-8} w^3/L^2)$ for $M\le|t|\le X^{7/10}$. Below $M$ use $O(1/|t|)$ by the first difference bound. Also $|b|\ll1/|t|$. Consequently the suppression in the squared integrand has exponent $\Omega(jw^3/L^2)=L^{1/6+o(1)}$, dominating both the log measure $O(L^{1/8+o(1)})$ and $H$. This proves (3).

## 3. Deleting bad tuples and bounding each remaining atom

Let $U=2^{\lceil(13/2)n^{1/3}u^{2/3}\rceil}$ and let $U_-$ be its value at $q=X$ using the same rounding rule. Then $\log U_-\sim (13/2)V$. For primes $r>U_-$ up to $e^{(1-2/l)W}$ use the [auxiliary estimate with improved constants, §4](endpoint-constant.md) on dyadic intervals $[P,2P]$ meeting this range. Here $3V\le\log P\le W$. Outside $O(P e^{-cH})$ exceptions per interval, each $r$ admits at least
$$
 \sqrt r\,\exp(-O(L^{1/4}l^2))
$$
even orders in $(r+1,r+1+\sqrt r/2)$ with prime factors at most $\exp(1+w_{\rm aux})<U_-$. Indeed $A=\log P\le (1-2/l)W$ gives $1+w_{\rm aux}\le (13/2)V(1-1/l+o(1/l))$ since the relative rounding cost is $O(L^{-1/8+o(1)})$. The base-two ceilings give $\log U_-\ge (13/2)V$ eventually, as $\lceil\log_2 n\rceil \log 2\ge\log n>l$. Call these primes good. This is purely a counting condition.

Delete every tuple having an exceptional prime above $U_-$, a repeated prime above $U_-$, or more than $C_0 j l$ prime factors counted with multiplicity among the last $j$ positions. The deleted probability is $O(\exp(-c_2H))$.

* For a uniform integer position the probability of divisibility by $r\le 2M$ is at most $3/r$. Summation over the $O(W)$ dyadic intervals gives the exception estimate. For a prime position of fixed label use the conditional mass $O(w e^{-w_s})$ and the exceptional count on the bounded number of dyadic intervals intersecting that bin. These estimates are uniform in the list of labels.
* For two integer positions the collision bound uses $\sum_{r>U_-}9/r^2$. A square in one position is bounded the same way, since $r^2\le2M$ for such a square. A collision with a specified prime in an integer position has probability at most $3/U_-$. For two prime positions condition on the labels and use independence and the single atom bound. The polynomial number of position pairs is harmless.
* For an integer position the expectation of $(3/2)^{\Omega(d)}$ is at most $2\prod_{p'\le2M}(1-3/(2p'))^{-1}\le L^{O(1)}$. Independence and Markov give a tail $\le e^{-jl}$ for a sufficiently large $C_0$. Here $jl\gg H$.

For a retained tuple the product of the first $h$ primes is $\exp(hw+O(h))$ since the labels sum to zero. Its probability is bounded by the reciprocal of that product times $(Cl)^h(2hm+1)$, including the cost of conditioning. The integer positions contribute $M^{-j}=\exp(-jw+O(j))$. Thus each tuple has mass at most $X^{-1}\exp(O(k\log l))$. Each distinct $N/2$ admits at most $k^{h+C_0jl}$ such ordered tuples by assigning its labeled prime factors to positions. Bin labels are determined by the primes. Consequently the largest retained atom is bounded by
$$
 X^{-1}\exp\left((1+o(1))k\log k\right)
   = X^{-1}\exp\left((5/12+o(1))S\right).                            \tag{4}
$$
Spreading the bins is essential to this estimate. A fixed-width prime law would lose a factor of order $w$ per prime in the tuple bound, changing the leading coefficient.

Write $F_1$ for the remaining smoothing without renormalization. Since $\int(F-F_1)$ is exactly the lost mass and $F\ge F_1$, Markov and (3) show $F_1\gg k^{-1/2}$ outside a set of length $O(\exp(-c_3H))$ in $[0,\log 2+\eta]$. Test the segment $[\log(q/X),\log(q/X)+\eta/4]$. The overlap is $O(\sqrt X)$ for integer centers and $O(1)$ for square centers. If there is a good point in the segment, every contributing $N$ lies in
$$
 qe^\eta<N\le qe^{9\eta/4},\qquad q+1<N<q+1+\sqrt q/2.
$$
By (4) and the bounded kernel height $\|\psi\|_\infty/\eta$, there are at least $\sqrt q\exp(-(5/12+o(1))S)$ distinct such orders. This proves the required lower bound for orders before accounting for deterministic splitting failures. All these traces are ordinary since $0<N-q-1<\sqrt q/2<p$.

## 4. Paying for the deterministic test

Use the [nested test](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/nested-blocks.md) with the following separate budgets. Count points, remove all prime factors through $U$ by trial division with multiplicity, then run the paired splitting test on the remaining order, checking each split by exact division. Use
$$
 T=2^{\lceil n^{3/10}\rceil},\qquad b=3b_0,\qquad
 m_0=2^{\lceil\log_2(3b)\rceil},\qquad t=\lfloor n/(8m_0)\rfloor .
$$
Use the low $2tm_0$ bits of the original full group order, before stripping, as coefficients of the degree $<2t$ polynomial over $\mathbb F_{2^{m_0}}$ specified in [Zhang’s polynomial sampler, §4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/polynomial-blocks.md). Its $T$ evaluations give triples of $b$-bit words. The same list is used in each branch. Use every positive odd multiplier through $U$, repeating the list $2n$ times and then performing $2n$ doublings. Accept exactly if all leaves, including removed primes, have bit length at most $b_0$. If the sampler dimensions fail on small inputs use full trial division there. All exponents can be rounded by integer operations.

For the counted orders, every remaining prime is good, occurs once and has bit length at most $b_0$. The distinction between $b$ for sampling and $b_0$ for acceptance matters. For a fixed pair $r,r'$ of distinct such primes the [paired event, §1](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/pair-sampling.md) has probability $\delta\ge\exp(-O(L^{1/4}l^2))$ for each uniformly sampled triple. In fact [Lenstra, Propositions 1.9 and 1.16](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf) supply the pointed-model bound at $r$ from the even orders above. The other projection has odd order with probability bounded below by an absolute positive constant. The CRT loss is bounded since $2^b>2rr'$. After the odd multipliers and doublings, the first point and the second cannot have followed identical order tests. The argument uses the even order and smoothness conditions, without any further lower bound on $r$ beyond making these estimates valid.

Under a uniform seed the evaluations are $2t$-wise independent. Expanding the centered $2t$-th moment, tuples with a singleton index vanish and a tuple using $i$ indices contributes at most $\delta^i$ in absolute value. Since $T\delta\ge1$, the probability of no success is at most
$$
 t(2t)^{2t}(T\delta)^{-t}\le\exp(-\Omega(kL^{3/10})).
$$
Here $t\asymp k$, $2tm_0\le n/4$, $T<2^{m_0}$ eventually. Each pair is odd, so among consecutive multiples of $rr'$ the seed runs through all values periodically. Summing the miss bound over pairs in any Hasse interval and charging one incomplete period per pair loses at most
$$
 O\left(n^2\sqrt q\exp(-\Omega(kL^{3/10}))+2^{n/4}\exp(O(W))\right).
$$
Indeed the sum of $1/(rr')$ over the pairs is $O(n^2)$ even using the harmonic sum over all integers up to $e^W$. This is negligible compared with the lower bound in §3. Every remaining counted order passes. By the same class-number bounds used in [Zhang’s count, §6](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/smooth-part.md), the central ordinary traces give the class lower bound in (1). Discarding two traces and powers of $\log q$ does not change it.

The deterministic test takes $TU n^{O(1)}$ bit operations using polynomial space, with $\log T=o(V)$ and $\log U\sim (13/2)V$. On acceptance the cited written algorithm uses $n^{O(1)}\exp(O(\sqrt{b_0\log(2b_0)}))$ per block, whose log is $o(V)$ since $7/24<1/3$. All block sizes are certified by the test. No distribution result is needed for the time bound on any accepted input.

## 5. Matching ceiling on coverage

Let $W_+$ be the maximum of $b_0\log2$ over the interval. Any order admitting such a decomposition is $e^{W_+}$-smooth. Take $\sigma=\log(L/W)/W_+$. Rankin's inequality bounds the count of such integers up to $3X$ by
$$
 (3X)^{1-\sigma}\prod_{p'\le e^{W_+}}(1-(p')^{-1+\sigma})^{-1}
 \le X\exp(-(5/12+o(1))S).
$$
Indeed $\sigma L\sim(5/12)S$. The log Euler product is $O(\log W_+ + e^{\sigma W_+})=o(S)$ by the prime number theorem and partial summation, splitting the integral of $e^{\sigma v}/v$ at $1/\sigma$. Higher powers are bounded uniformly as $\sigma\to0$.

Each integer belongs to $O(\sqrt X)$ Hasse intervals for integer centers and $O(1)$ for square centers. The ordinary class count at a single trace is $O(\sqrt X\,L l^2)$ by the class-number bound of Schoof (Theorem 4.6) and Lenstra (Proposition 1.8) as used in the cited §6. The prime-square case here uses that extension of the argument. Thus $\sum_q D_q/q\le X^{1/a}\exp(-(5/12+o(1))S)$. Markov with a factor $e^H$ above this last average normalized by $X^{1/a}$ proves the upper bound in (1), since $H=o(S)$. The same exceptional estimate also holds for all integer centers and square centers for the number of smooth integers in their Hasse intervals, without a primality assumption.

## Scope of checks

[SharpTrade.lean](SharpTrade.lean) checks the relationships among the leading powers, including the $1/24$ margin and the optimum within the specified parameter inequalities. [check_trade.py](check_trade.py) exercises exact rational schedules. [check_bins.py](check_bins.py) tests the conditioning, transform inequality, mass accounting and segment overlap in finite examples. None of these checks verifies an asymptotic analytic estimate. The new distribution claim in (1) is conditional on the correctness of its written proofs and cited inputs in the ordinary mathematical sense. It is not a proof of a new worst-case time exponent.
