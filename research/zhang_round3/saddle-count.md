# A sharper coverage estimate by tilting the prime law

The leading $5/12$ loss in [sharp-third.md](../zhang_next/sharp-third.md) can be sharpened to a common finite prime sum with a power-saving error. This uses the same deterministic test with coefficient $11/5$ from [spread-auxiliary.md](spread-auxiliary.md). The tilt is used only to count inputs. No prime sum or tilt parameter is supplied to the algorithm. The [two-degree refinement](shorter-moments.md) permits replacing $11/5$ throughout by $1.93$, with the same coverage formulas.

## 1. Statement

Use $L=\log X$, $l=\log L$, $W=L^{7/12}l^{5/12}$ and the order bit cap $b_0$ of [sharp-third.md](../zhang_next/sharp-third.md). Write
$$
 B=b_0\log2,\qquad k_0=L/B,\qquad
 \mathcal P_B=\{p'\text{ prime}: e^{0.85B}\le p'<e^B\}.
$$
Determine $\sigma$ and $Z$ by
$$
 \sum_{p'\in\mathcal P_B}(\log p')(p')^{\sigma-1}=L,\qquad
 Z=\sum_{p'\in\mathcal P_B}(p')^{\sigma-1}.
$$
For $q=p^d\in[X,2X]$, $d=1,2$ separately, use $C_q,D_q$ as in that note, now with the $11/5$ time coefficient. For every $q$ outside $O(X^{1/d}e^{-cJ})$ exceptions, each $A_q\in\{C_q,D_q\}$ satisfies
$$
 \log(q/A_q)=\sigma L-Z+O(L^{3/8}l^2),
 \qquad J=L^{1/8}l^{5/4}.                                          \tag{1}
$$
In particular
$$
 \log(q/A_q)=k_0(\log k_0+\log\log k_0-1+o(1)).                  \tag{2}
$$
Using the actual rounded cap matters at this precision. There are at most two values of $n=3+\lceil\log_2q\rceil$ on the dyad, so at most two values of $B$. For each value prove the count on the whole dyad and then restrict to the appropriate centers. We have $B/W\to1$. The log errors in (1) are smaller than $k_0/(\log k_0)^b$ for every fixed $b$.

The proof also allows $j=\lfloor k_0/(l^2\log l)\rfloor$ in place of $j=\lceil L^{3/8}\rceil$. With this choice the log error in (1) becomes $O(k_0/\log l)$ and the exception exponent becomes $J=L^{1/6}l^{-7/6}/\log l$. This still gives (2).

## 2. The saddle point and the upper count

Put $\xi=\sigma B$. The equation defining $\sigma$ has a unique positive solution for large $L$. Its left side increases continuously from $O(B)$ at zero to infinity. For $\xi$ between $\tfrac12\log k_0$ and $2\log k_0$, the prime number theorem and partial summation show that the left side equals
$$
 (1+o(1))\int_{0.85B}^{B}e^{\sigma v}\,dv
 =(1+o(1))B e^\xi/\xi .
$$
Indeed $\sum_{p'\le t}\log p'=t+o(t)$ uniformly on this range of prime sizes. The weight $t^{\sigma-1}$ decreases and the upper endpoint term is $o(B e^\xi/\xi)$, so the relative error tends to zero uniformly. The two test values bracket the solution. Thus $e^\xi/\xi\sim k_0$, giving $\xi=\log k_0+\log\log k_0+o(1)$. The weighted mass lies within $o(B)$ of the upper log endpoint in probability by the same calculation with any fixed smaller endpoint. Since $\log p'\ge0.85B$ this gives $Z\sim k_0$, and hence (2) follows from (1).

Every order admitting the prescribed decomposition is $e^B$-smooth. Rankin's inequality bounds the count of such integers up to $3X$ by
$$
 (3X)^{1-\sigma}\prod_{p'< e^B}(1-(p')^{\sigma-1})^{-1}.
$$
The log product is $Z+O(1+e^{0.85\xi}\log B)$ by the reciprocal prime bound for the omitted primes and the absolutely summable higher powers, since $\sigma\to0$. This error is $L^{17/48+o(1)}=o(L^{3/8})$. There is no prime at $e^B=2^{b_0}$ for large $X$. Apply the interval incidence and per-trace class bounds of [sharp-third.md, §5](../zhang_next/sharp-third.md). Markov's inequality with factor $e^J$ yields
$$
 \log(q/D_q)\ge\sigma L-Z-O(jl^2)
$$
outside the stated exceptions. The cost $O(l+J)$ is absorbed in $O(jl^2)$ in both schedules.

## 3. Centering without any local limit theorem for the primes

For the auxiliary estimate use [spread-auxiliary.md, §§1–4](spread-auxiliary.md) with $B$ replacing its outer $W$, and $H_B=V^2/B$, where $V=L^{1/3}l^{2/3}$. Its proof carries over because $B\sim W$, $H_B\sim H$, and the identity $W^{1/4}l^{3/2}=H^{7/4}$ becomes $B^{1/4}l^{3/2}\sim H_B^{7/4}$. The strict constant margins are unchanged. In particular every dyad needed up to $e^B$ has the required auxiliary estimate. The condition $\log U_-\ge(11/5)V$ and the slack in that estimate still place the auxiliary factors under the deterministic cutoff.

First ignore auxiliary exceptions. Draw primes independently from $\mathcal P_B$ with probability $(p')^{\sigma-1}/Z$. The mean log is exactly $\mu=L/Z\sim B$. Reserve $j$ integer slots in either schedule of §1, and set $R=L-\log2-j\mu$. Consider partial sums $S_i$ of successive prime logs. There are a fixed integer $h=Z-j+O(\sqrt Z)$ and a number $z_0\in[0,B]$ such that
$$
 \Pr(R+z_0\le S_h\le R+z_0+1)\gg (B\sqrt Z)^{-1}.                \tag{3}
$$
Indeed at the two integers obtained by rounding $Z-j\pm10\sqrt Z$ outwards, the expected sums bracket $R$ by at least $8B\sqrt Z$ each for large $L$. Their variances are at most $2ZB^2$. Chebyshev and a union bound give positive constant probability of a crossing between these indices. The first overshoot is at most $B$, and there are $O(\sqrt Z)$ possible crossing indices and $O(B)$ unit bins for it. Pigeonholing proves (3). In particular $h$ is fixed independently of the center.

For the other $j$ slots draw independent uniform integers in $(M,2M]$, where
$$
 M=\left\lfloor \exp(\mu-\mu_0-z_0/j)\right\rfloor,\qquad
 \mu_0=2\log 2-1 .
$$
Here $\log M\sim B$ since $z_0/j\le B/j=o(B)$. Also $2M<e^B$ eventually. To see the required absolute slack, note that the fraction of the tilted prime mass on $B-2/\sigma\le\log p'\le B-1/\sigma$ is bounded below by a positive constant, by the same partial summation as in §2. Hence $B-\mu\gg1/\sigma\to\infty$.

The candidate order is $N=2\prod d_i$. In the continuous comparison replace each integer slot with $MU$ for $U$ uniform on $[1,2]$. The mean of their log sum is $j\mu-z_0+O(j/M)$. On (3) the resulting log displacement from $X$ is therefore centered within bounded distance of zero. The elementary local limit estimate for the continuous factors in [auxiliary.md, §1](../zhang_next/auxiliary.md) gives comparison density
$$
 \gg (B\sqrt{Zj})^{-1}
$$
throughout $[-1,2]$. A polynomial lower bound suffices.

## 4. Frequency estimates for the wider prime range

As in [spread-auxiliary.md, §5](spread-auxiliary.md), condition each prime and integer slot separately to avoid bad auxiliary primes above $U_-$. In the prime law this costs at most $e^{-c_1H_B}$ per slot. The mass of any prime $p'$ is at most $e^\xi/(Zp')$, and the factor $e^\xi/Z$ and the number of dyads are polynomial in $L$. In an integer slot sum $3/p'$ over the bad primes. The laws remain independent. Compare to the original unconditioned continuous comparison of §3. Below $|t|\le L^{100}$ the inverse transform error after smoothing is $O((h+j)L^{100}e^{-c_1H_B}+ j L^{200}/M)$, negligible against the density lower bound. Keep the smoothing kernel and $\eta$ of [sharp-third.md, §2](../zhang_next/sharp-third.md).

On $L^{100}<|t|\le T=X^{7/10}$ estimate the two laws separately. Let $A(t)$ denote either one-slot prime transform. Its individual prime masses are at most $C l/p'$ by $e^\xi/Z=O(l)$. Put $h_0=\lceil0.85 k_0\rceil$. Two estimates suffice:
$$
 \int_{-T}^T |A|^{2h_0}\,dt\le e^{3k_0l},\qquad
 \operatorname{meas}\{|t|\le T:|A|> L^{-200}\}
 \le \exp(O(L^{1/8}l^{7/8})).                                     \tag{4}
$$
For either product length $s$ used below, group the coefficients of $A^s$ by $b\le\log n<b+1$ for integer $b$. There are $O(L)$ groups. In one group with length $Y_b=\lfloor e^{b+1}\rfloor$, the mass $\nu_n$ of a product satisfies
$$
 Y_b\max_n\nu_n\le e\,s!(C l)^s
$$
by unique factorization. For $s=h_0$, all nonempty groups have $Y_b>T$ eventually since $0.85^2>0.7$. Expanding the integrated square as in [sharp-third.md, §2](../zhang_next/sharp-third.md) gives $O(Y_b\log(2Y_b)\max\nu_n)$ per group. Cauchy–Schwarz across the groups costs only a polynomial factor in $L$. This proves the first inequality.

For the second take $s=\lceil 10^5 L\sqrt l/B^{3/2}\rceil$. If $|A|>L^{-200}$, some group has modulus above $e^{-200sl}/O(L)$. Now $\log Y_b\ge0.85sB$, and $Y_b\sum\nu_n^2\le e^{4sl}$. The Gram kernel estimate of [spread-auxiliary.md, §2](spread-auxiliary.md) applies separately on each group with $T=X^{7/10}$. For $\sqrt{Y_b}<|y|\le2T$ the exponent saved by Ford is at least
$$
 \left(\frac{(0.999\cdot0.85)^3\,10^{10}}{133.66\cdot0.7^2}-o(1)\right)sl .
$$
Hence the kernel bound $e^{-800sl}$ absorbs the norm and inverse squared threshold. The small-difference kernel has absolute integral $O(\log Y_b)$. This gives log measure $O(sl+l)$ after summing over groups, as claimed in (4).

The integer transform has modulus at most $e^{-c_2 B^3/L^2}$ in this middle range by [sharp-third.md, §2](../zhang_next/sharp-third.md), since $\log M\sim B$ and the perturbation $O(e^{-c_1H_B})$ is negligible. The continuous transform satisfies the same estimate. On the small-prime-transform set use the first bound of (4) and $L^{-400(h-h_0)}$, noting $h-h_0\ge0.1 k_0$ eventually. On the other set use the second bound of (4) and integer suppression $e^{-2c_2 j B^3/L^2}$. Here $j B^3/L^2\sim J$ and $L^{1/8}l^{7/8}=o(J)$ in both schedules. The tail above $T$ is unchanged. By Plancherel, away from the low-frequency supremum error the squared integral of the smoothed difference is $O(e^{-c_3J})$.

## 5. Product mass near the centers

Delete repeated primes above $U_-$ and tuples with integer-slot multiplicity above $C_0 j l$. The original bounds apply as in [spread-auxiliary.md, §5](spread-auxiliary.md) since the total normalizing cost is $1+o(1)$. Thus the deleted mass is $e^{-\Omega(V)}+e^{-\Omega(jl)}$. Both exponents dominate $J$. By the same positivity, Markov and covering argument there is a good segment point at all but $O(X^{1/d}e^{-cJ})$ centers, with retained smoothing at least a constant times $(B\sqrt{Zj})^{-1}$. It remains to estimate the mass of one retained order. Only products $N$ between $X$ and $3X$ need be considered.

Write $P_1$ for the product of the $h$ prime slots, $M_1$ for the product of the $j$ integer slots. The tuple has mass at most
$$
 (1+o(1))Z^{-h} P_1^{\sigma-1} M^{-j}
 \le X^{-1} Z^{-h} e^{\sigma L+O(j+1)} ,
$$
using $2P_1 M_1=N$, $M_1/M^j\le 2^j$ and $P_1\le3X$. For fixed $N/2$ with $h+b$ prime factors counted with multiplicity, $b\le C_0jl$, assign labeled prime factors first to the $h$ prime slots and then to the $j$ integer slots. There are at most
$$
 (h+b)!\,j^b/b!\le h!\exp(O(j l^2))
$$
representations. By Stirling's formula and $h=Z-j+O(\sqrt Z)$,
$$
 \log(h!Z^{-h})=-Z+O\big(\log Z+(h-Z)^2/Z\big)=-Z+O(jl^2).
$$
Hence the largest relevant retained atom is at most $X^{-1}\exp(\sigma L-Z+O(jl^2))$. Dividing the density lower bound by this mass times the smoothing kernel height gives at least $\sqrt q\exp(-\sigma L+Z-O(jl^2))$ distinct central ordinary orders.

Every large prime is simple, good, and smaller than $2^{b_0}$. In [sharp-third.md, §4](../zhang_next/sharp-third.md) replace the crude bound $e^W$ on possible prime sizes by $e^B$. As $B\sim W$, the estimates there still make the deterministic splitting losses negligible relative to this count. The class lower bound follows exactly as there. This finishes (1) and the alternate schedule. No new claim is made for worst-case inputs or for the fraction of accepted curves outside the error term.

## 6. Changing the constant in the block cap

For a fixed positive rational $\rho$, replace the bit cap by
$\lceil\rho n^{7/12}u^{5/12}\rceil$. Use the actual new $B$ and $k_0$ in (1). The leading time coefficient and leading log-loss coefficient on the original scales become
$$
 \frac{11}{5}\rho^{4/7},\qquad \frac{5}{12\rho}.
$$
Indeed in the auxiliary argument replace $W,V,H$ by $\rho W,\rho^{4/7}V,\rho^{1/7}H$. This preserves the scale identities and the strict numerical margins. In the trial-division and multiplier cutoff replace $11/5$ by $(11/5)\rho^{4/7}$, with the exponent ceiling computed by integer comparisons after raising to the twenty-first power. All other schedules in the algorithm use the new cap. The remaining estimates change by fixed positive multipliers. In particular $jB^3/L^2\asymp J$ in either schedule, which suffices. For example $\rho=13/2$ gives time coefficient below $6.42$ and log-loss coefficient $5/78$. This comparison changes the accepted family.

The finite checks in [check_saddle.py](check_saddle.py) concern the two schedules, toy first-crossing distributions and atom bounds. [Spread.lean](Spread.lean) checks rational inequalities, finite mass and pigeonhole lemmas. They do not prove the asymptotic estimates.
