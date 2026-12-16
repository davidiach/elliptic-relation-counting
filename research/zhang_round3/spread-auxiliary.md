# A smaller auxiliary cutoff from spread primes

The one-third theorem in [sharp-third.md](../zhang_next/sharp-third.md) still holds with the time coefficient **11/5** in place of 13/2. This changes neither the order cap nor the leading coverage loss. It uses two modifications to [the uniform estimate](../zhang_next/endpoint-constant.md). Spreading the auxiliary primes alone gives **3**. Truncating the integer draws and letting them occupy almost all positions gives **11/5**. This is a written argument. The [two-degree refinement](shorter-moments.md) further reduces the second coefficient to $1.93$.

## 1. Two choices of parameters

Use the outer parameters
$$
 L=\log X,\quad l=\log L,\quad W=L^{7/12}l^{5/12},\quad
 V=L^{1/3}l^{2/3},\quad H=V^2/W .
$$
For each auxiliary dyad $[P,2P]$ with $V\le A=\log P\le W$, write $z=\log A$. Either row in the table gives the following conclusion. Except for $O(Pe^{-cH})$ integer centers $x\in[P,2P]$, there are at least
$$
 \sqrt P\exp(-O(L^{1/4}l^2))
$$
distinct even integers in $(x+1,x+1+\sqrt x/2)$ whose prime factors have logarithm at most $D\sqrt{AH}(1-1/(2l))$. All constants are uniform in the indicated dyads.

| $D$ | $j$ integer slots | $\tau$ | $R$ | $g$ | $b_*$ | $v$ |
|---|---|---|---|---|---|---|
| $3$ | $\lfloor 2k/5\rfloor$ | $0.51$ | $2.3$ | $0.146$ | $0.0042$ | $200z$ |
| $11/5$ | $k-\lfloor k/z\rfloor$ | $0.501$ | $2.2$ | $0.143$ | $0.00446$ | $z^4$ |

Take
$$
 w_0=(1-1/l)D\sqrt{AH},\quad k=\lfloor(A-\log 2)/w_0\rfloor,
 \quad w=(A-\log 2)/k,\quad a=k-j,\quad T=P^\tau .
$$
The uniform estimates of [endpoint-constant.md, §4](../zhang_next/endpoint-constant.md) are unchanged by these fixed multipliers and the factor $1-1/l$. In particular $w/w_0=1+O(1/k)$, $L^{1/8+o(1)}\le k\le L^{1/4+o(1)}$, $Az/w^2=o(1)$ and $w^3/A^2=o(1)$. The ratio $k/H$ dominates every fixed power of $l$.

In the $a$ prime slots use the spread law of [sharp-third.md, §1](../zhang_next/sharp-third.md) with $m=\lfloor w/(20l)\rfloor$, offsets $w_s=w+3s$, and labels conditioned to sum to zero. Sample uniformly within the two prime intervals of log offsets $[-1,-1/2]$ and $[1/2,1]$ about $w_s$, mixing so that the mean offset about $w_s$ vanishes. Before conditioning, a prime $p'$ has mass $O(l/p')$. This uses the prime number theorem on fixed-ratio intervals and the disjoint bins. The conditioning probability is at least $1/(2am+1)$ by unimodality.

For the other $j$ slots take independent uniform integers in $(M,2M]$, where $M=\lfloor e^{w-\mu-z_0/j}\rfloor$, $\mu=2\log 2-1$. As in that same section, take $|z_0|\le 2\sqrt k$ so that the total prime offset is within $\sqrt j$ of $z_0$ with probability bounded below. This follows by conditioning on the labels, using the variance bound $a\le k$, and then subdividing, since $j\gg k$. The continuous comparison uses $MU$ with $U$ uniform on $[1,2]$. It has density $\gg k^{-1/2}$ near $[0,\log2]$ on the log scale of the product $2\prod d_i/P$. The largest log factor is at most $w+3m+1\le (1-1/(2l))D\sqrt{AH}$ eventually.

In the second row only, restrict **each** integer slot to $\Omega(d)\le C_0z$ and normalize it separately. The $j$ restricted slots remain independent. Choose $C_0$ so that the rejected probability per slot is at most $A^{-400}$ by $\mathbb E(3/2)^{\Omega(d)}\le A^{O(1)}$ as in [auxiliary.md, §4](../zhang_next/auxiliary.md). The continuous comparison law stays the same.

## 2. Bound for large prime sums

Let $Q=2am+1$. For $0\le u<Q$ let
$$
 C_u(t)=\mathbb E\left[e^{2\pi i u s/Q}e^{-it(\log p'-w)}\right]
$$
for one unconditioned prime draw with label $s$. If $C(t)$ denotes the characteristic function of the sum of the $a$ conditioned prime offsets from $w$, then
$$
 |C(t)|\le \min\left(1,Q\max_{u<Q}|C_u(t)|^a\right).
$$
Indeed the discrete Fourier average of $C_u(t)^a$ selects exactly label sum zero, since the total absolute displacement in labels is at most $am$. Divide by the conditioning probability. Also $|C(t)|\le\max_s|A_s(t)|^a$ by conditioning on the labels, with $A_s$ the characteristic function within bin $s$.

For $r=\lceil R A\sqrt z/w^{3/2}\rceil$, we claim
$$
 \operatorname{meas}\{ |t|\le T : \max_{u<Q}|C_u(t)|>1/2\}
 \le e^{g r z}.                                                     \tag{1}
$$
In $C_u(t)^r$, collect products $n$ by their total label $s'$, which ranges over $[-rm,rm]$. Ignoring a unit phase depending on $u,s',t$, each sum is $\sum_n\nu_{s',n} n^{-it}$ where the coefficients are the **unconditioned** product probabilities with that label sum. The integer length for this particular sum is
$$
 J_{s'}=\lfloor e^{rw+3s'+r}\rfloor.
$$
Since $\log n\ge rw+3s'-r$, unique factorization gives
$$
 J_{s'}\sum_n\nu_{s',n}^2
 \le J_{s'}\max_n\nu_{s',n}\le e^{2r} r!(C_1 l)^r
 \le \exp((1/7+o(1))rz).
$$
Indeed $\log w/z\ge4/7-o(1)$ and $\log r/z=1-3(\log w)/(2z)+o(1)\le1/7+o(1)$, with $r\to\infty$ uniformly. Splitting by the label sum keeps the ratio of upper to lower product sizes at most $e^{2r}$ in this estimate.

On the set in (1), at least one of these sums has modulus greater than $2^{-r}/(2rm+1)$. No union over phases is necessary since the component moduli are independent of $u$. For each component let $E$ denote the set where it passes this threshold. Use the integral bound in [endpoint-constant.md, §2](../zhang_next/endpoint-constant.md) with length $J=J_{s'}$ and kernel $J^{-1}\sum_{n\le J}n^{iy}$. Its absolute integral for $|y|\le\sqrt J$ is $O(\log J)$. For $\sqrt J<|y|\le2T$ discard the terms up to $J^{0.999}$ and apply the first difference estimate or [Ford, Theorem 2](https://arxiv.org/pdf/1910.08209#page=4) on the other dyadic intervals. The exponent saved by Ford is at least
$$
 \left(\frac{0.999^3R^2}{133.66\tau^2}-o(1)\right)rz
$$
because $\log J\sim rw$ uniformly. The leading coefficient exceeds $0.151$ and $0.1438$ in the two rows, respectively. All other terms and the fixed prefactors are absorbed, giving the bound $e^{-0.1435rz}$ on the kernel here. The same row and column integral argument yields
$$
 |E| \left(\frac{2^{-r}}{2rm+1}\right)^2
 \le e^{(1/7+o(1))rz}\left(O(\log J)+|E| e^{-0.1435rz}\right).
$$
Since $1/7<0.1435$, the last term is absorbed. The logs of the inverse squared threshold and the number of components are $O(r+z)=o(rz)$. Taking their union proves (1), since both values of $g$ exceed $1/7$.

We also need the weaker estimate
$$
 \operatorname{meas}\{|t|\le T : \max_{u<Q}|C_u(t)|> e^{-v}\}
 \le \exp(O(H l^{10})).                                             \tag{2}
$$
Here $|C_u|\le\max_s |A_s|$. For each bin repeat the preceding argument with
$r'=\lceil10^3 A\sqrt{z+v}/w^{3/2}\rceil$ and threshold $e^{-vr'}$ for the $r'$-fold sum. Since $w_s\sim w$ uniformly, the corresponding length $J=\lfloor e^{r'(w_s+1)}\rfloor$ gives $J\sum\nu_n^2\le e^{4r'z}$ by the single-bin prime atom bound $O(w e^{-w_s})$. The kernel now saves more than $10r'(z+v)$ in its exponent, absorbing both the norm and inverse squared threshold. The log measure is $O(r'(z+v)+z)=O(Hl^{10})$, using $A\sqrt z/w^{3/2}=O(H/z)$ and summing over bins. This proves (2).

## 3. Integer estimates and the mean square

Write $B_0(t)$ for the original law of one integer offset, $B(t)$ for the law actually used and $b(t)$ for its continuous comparison. The integer estimate of [endpoint-constant.md, §1](../zhang_next/endpoint-constant.md) gives, uniformly on $M\le |t|\le T$,
$$
 |B(t)|\le \exp(-b_* w^3/A^2).
$$
For the second row, replace $0.012$ in its estimate of $\Delta/d^2$ by $0.0114$, allowed uniformly since $(3/8)e^{-7/2}<0.0114$. Then $(1/6-0.0228)/(128\cdot0.501^2)>0.00447$. The slack down to $0.00446$ absorbs the error $|B-B_0|\le2A^{-400}=o(w^3/A^2)$ as well as the original additive errors. In both rows $|B|\ll 1/|t|+A^{-400}$ below $M$ for $|t|\ge1$, and $|b|\ll1/|t|$.

Smooth as in [auxiliary.md, §3](../zhang_next/auxiliary.md) using $\eta=1/(64\sqrt P)$. For the difference of the two smoothed densities write the Fourier inverse restricted to $|t|\le A^{100}$ separately. Its **supremum** is
$$
 O\left(j A^{200}/M + j A^{100} A^{-400}\right)=o(k^{-1/2})
$$
by the Riemann sum estimate and telescoping. This distinction is important. Polynomial truncation errors are harmless in this supremum bound, and would be too large for the desired exponential mean-square estimate.

For the rest apply Plancherel, with integrand bounded by a constant times $|C(t)|^2|B^j-b^j|^2$ times the squared kernel transform. Above $T$ use 1000 integrations by parts for cost $O(P^{1000}T^{-1999})=O(P^{-1})$. Between $A^{100}$ and $T$ split as follows.

* On $\max_u |C_u|>1/2$, the contribution is
$$
 O\left(e^{g r z}\left[e^{-2 b_* j w^3/A^2}+A^{-100j}\right]\right).
$$
Here $grz\le(gR(7/12)^{3/2}D^{-3/2}+o(1))H$ by $W^{1/4}l^{3/2}=H^{7/4}$, whereas $2 b_* j w^3/A^2=(2b_* (j/k)D^2+o(1))H$. The first coefficient is below $0.029$ and $0.0430$ respectively. The second tends to $0.03024$ and $0.0431728$ respectively. This gives $O(e^{-cH})$.
* On $e^{-v}<\max_u |C_u|\le1/2$, use (2) and $|C|\le Q2^{-a}$. Since $a/(H l^{10})\to\infty$ in both rows, the bound is sufficient.
* On $\max_u|C_u|\le e^{-v}$ in the first row, use the discrete Fourier projection with the smaller exponent $a_0=\lceil0.55k\rceil$. More precisely $|C|^2\le Q^2 e^{-2v(a-a_0)}\max_u|C_u|^{2a_0}\le Q^2 e^{-2v(a-a_0)}\sum_s|A_s|^{2a_0}$. Each last power has integral at most $e^{3kz}$ up to $T$ by the single-bin product estimate of [sharp-third.md, §2](../zhang_next/sharp-third.md), now with $a_0 w_s\sim0.55A>\tau A$. This is absorbed by $a-a_0\ge0.04k$ eventually.
* In the last range for the second row, $|C|^2\le Q^2e^{-2av}$. The comparison term $|b|^{2j}$ has bounded integral for $|t|\ge A^{100}$. To integrate $|B|^{2j}$, each product of the $j$ restricted integer draws has at most $j^{C_0jz}$ ordered representations by assigning its prime factors to positions. Its mass is at most $(2/M)^j j^{C_0jz}$. The upper product size $J=(2M)^j$ exceeds $T$ eventually since $j/k\to1$. Expanding the integrated square gives
$$
 \int_{-T}^T|B(t)|^{2j}\,dt\ll(T+J\log(2J))(2/M)^j j^{C_0jz}
 \le e^{O(kz^2)}.
$$
Indeed off-diagonal terms for distinct products $n,n'$ have kernel at most $2J/|n-n'|$. Since $av\sim kz^3$, the contribution is $O(e^{-cH})$ here too.

Thus the difference is a uniform $o(k^{-1/2})$ plus a function whose squared integral is $O(e^{-cH})$. In the first row delete tuples with total prime multiplicity in the integer slots above $C_0 jz$ as in [auxiliary.md, §4](../zhang_next/auxiliary.md). This costs $e^{-jz}$ in mass. The second row needs no such deletion. By positivity and Markov's inequality the retained density is $\gg k^{-1/2}$ outside a set of length $O(e^{-c'H})$ on $[0,\log2+\eta]$. Every retained tuple has mass at most $P^{-1}e^{O(kz)}$ by the conditioning cost $Q$, the prime atom bounds and the integer slot bounds. Each output has at most $k^{a+C_0jz}$ such tuples. Therefore the atom bound is $P^{-1}e^{O(kz^2)}$. The interval covering of that same section gives the stated count since $kz^2=O(L^{1/4}l^2)$.

## 4. Substitution in the one-third theorem

Set $U=2^{\lceil D n^{1/3}u^{2/3}\rceil}$ and define $U_-$ at the left endpoint as in [sharp-third.md, §3](../zhang_next/sharp-third.md). Every relevant dyadic interval now has $V\le A\le W$, since $D>1$ and $\log U_-\ge D V$ for large $X$. All smooth auxiliary factors fit under $U_-$ by $\sqrt{AH}\le V$. The density, exception and size hypotheses of that section hold unchanged. The low-bit seed argument, trial count, block solver and coverage upper bound remain the same. In particular the other time terms have logs $o(V)$ and the leading upper coefficient becomes $D$.

## 5. A smaller exceptional set of outer fields

In either row the outer estimate in [sharp-third.md](../zhang_next/sharp-third.md) can also use $O(X^{1/d}e^{-cJ_*})$ exceptions among $q=p^d$ for each $d=1,2$, where
$$
 J_* = \frac{W^2}{L l\log l}=\frac{L^{1/6} l^{-1/6}}{\log l}.
$$
The improvement comes from imposing the auxiliary prime condition before smoothing.

Reset $k,w,m$ to the outer parameters of that note, now taking $j=\lfloor k/(l\log l)\rfloor$ and $h=k-j$. Both $j/\sqrt k\to\infty$ and $jl=o(k)$ hold, so the continuous comparison and final leading atom estimate for the original law are unchanged. Determine the bad primes larger than $U_-$ from the dyads of §1 as before. In every prime slot, keep the same bin label law with the sum conditioned to vanish. Within each label condition the prime draw to avoid the bad primes. For every integer slot condition the draw to avoid divisibility by any bad prime. Keep all slot draws independent given the labels. The probability removed is at most $e^{-c_1H}$ for each draw, uniformly in the labels. For a prime position this follows by the fixed-bin atom bound and the bounded number of dyads it meets. For an integer position sum $3/p'$ over the bad primes in $O(W)$ dyads.

Keep the original comparison law and its original centering. Each single-slot characteristic function changes by at most $2e^{-c_1H}$. By telescoping given the labels and averaging, the log-product transform changes by at most $2k e^{-c_1H}$. On $|t|\le L^{100}$ the inverse transform of the smoothed difference therefore has supremum
$$
 O(k L^{100}e^{-c_1H}+ jL^{200}/M)=o(k^{-1/2}),
$$
including Riemann sum error at the original integer slot size $M$. On $L^{100}<|t|\le X^{7/10}$ estimate the two transforms separately. The altered prime laws have the same uniform atom bounds up to a bounded factor. Thus (2) and both prime estimates in §2 of the outer proof hold separately for each law. The altered integer transform satisfies
$$
 |B(t)|\le e^{-c_2w^3/L^2}
$$
on the entire indicated range. This uses the original estimate on $|t|\ge M$, the bound $O(1/|t|)$ below $M$, and $e^{-c_1H}=o(w^3/L^2)$. The continuous comparison transform also satisfies this estimate. Hence the squared integral of the remaining difference is $O(e^{-c_3J_*})$ by the same frequency split. Indeed $jw^3/L^2\sim J_*$, whereas the log measure of the large-prime-sum set is $O(L^{1/8+o(1)})=o(J_*)$. The high-frequency tail is unchanged.

Only collisions and the multiplicity tail still need deletion. Their probabilities are at most $e^{-\Omega(V)}$ and $e^{-\Omega(jl)}$, respectively, by the original bounds, since the total normalizing factor given any label list is at most $(1-e^{-c_1H})^{-k}=1+o(1)$. Both exponents dominate $J_*$. This normalization also preserves the leading atom estimate, since $jl=o(k)$. The outer center covering therefore costs $O(X^{1/d}e^{-cJ_*})$ exceptions. The moment argument for the seed has no new failure term. In the coverage upper bound use Markov with $e^{J_*}$ in place of $e^H$, allowed since $J_*=o(S)$. Neither the deterministic test nor its time cost changes.
