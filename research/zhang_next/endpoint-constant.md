# A smaller constant at the four-sevenths endpoint

This written argument refines the comparison in [Zhang, Four-sevenths, §§1–4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/four-sevenths.md). With Zhang’s original fraction of integer draws the smoothness constant can be reduced from $10^8$ to **9**. A fraction of $2/5$ gives **8** with a larger loss in the count. The improvement concerns a smooth-number estimate. The power $4/7$ is unchanged.

Use natural logarithms, $L=\log P$, $l=\log L$, $S=L^{1/7}l^{6/7}$, $W_0=C L^{4/7}l^{3/7}$, $k=\lfloor (L-\log 2)/W_0\rfloor$, $W=(L-\log 2)/k$, $Y=e^W$. Set $j=\lfloor\theta k\rfloor$ with $0<\theta\le 2/5$ fixed and $a=k-j$. Use the distributions, centering, kernel, smoothed functions $F,G$ and characteristic functions $A,B,b$ of Zhang’s §§1 and 4.

**Theorem.** For fixed positive $C$ such that
$$
 0.0084\,\theta C^{7/2}>4.38,                                      \tag{1}
$$
one has $\int |F-G|^2\ll e^{-cS}$ for some $c>0$. This includes $(\theta,C)=(1/4,9)$ and $(2/5,8)$.

Set $T=P^{0.51}$. The proof refines the pointwise bound on $B$ and integrates the Gram kernel only over frequencies where $|A|>1/2$.

## 1. Near-unit bound for integer draws

For $N\le |t|\le T$ we claim
$$
 |B(t)|\le \exp(-0.0042 W^3/L^2).                                   \tag{2}
$$
Write $\lambda=\log|t|/\log N$, with $\log N=W+O(1)$. For $1\le\lambda\le l$, [Ford, Theorem 2](https://arxiv.org/pdf/1910.08209#page=4) gives an upper bound $9.463\exp(-\log N/(133.66l^2))=o(1)$, sufficient as $W^3/L^2=o(1)$. A zero shift follows by continuity.

For $\lambda>l$ use $d=\lceil2\lambda\rceil$, $M=\lfloor N^{1/4}\rfloor$, $D=d(d+1)/2$ and **both moment orders $u=2d^2$**. With both shift lengths $M$, the full second set and all powers, [Ford, Lemma 5.1](https://arxiv.org/pdf/1910.08209#page=42) gives Zhang’s equation (4) with these orders. The two additive errors sum to at most $3N^{-1/2}$. The final term raised to $2u^2$ is
$$
 (5u)^d M^{-4u+D}J_{u,d}(M)^2\prod_{i=1}^{d}U_i,\qquad
 U_i=\min\left(2uM^i,4+\frac{u|t| M^i}{\pi i N^i}
                          +\frac{4\pi i(2N)^i}{u |t|M^i}\right).
$$
Here $i$ denotes an integer. The **first** assertion of [Ford, Theorem 3](https://arxiv.org/pdf/1910.08209#page=6) applies for all sufficiently large $P$ since $d\to\infty$ uniformly. It gives
$$
 \log J_{u,d}(M)\le (2u-D+\Delta)\log M+O(d^3\log d),\quad
 \Delta=\tfrac38d^2\exp(-7/2+1.7/d)\le0.012d^2.
$$
After division by $M^i$, each $U_i$ with $\lambda\le i\le2\lambda$ saves the exponent $\min(i/4,i-\lambda,\lambda-i/2)$ of $N$, up to a factor $\exp(O(d+\log d))$. Summing these savings gives
$$
 \lambda^2\int_1^2\min(x/4,x-1,1-x/2)\,dx+O(\lambda)
 =\lambda^2/6+O(\lambda).
$$
The minimum is $x-1$ up to $4/3$ and $1-x/2$ thereafter. On the other indices take $U_i/M^i\le2u$. Since $d\log d/\log N=O(Ll/W^2)=o(1)$, the log of the expression before taking the root is bounded above by
$$
 -\left(\tfrac16-0.024-o(1)\right)\lambda^2\log N.
$$
Here $2\Delta\log M\le (0.024+o(1))\lambda^2\log N$. Now $2u^2=(128+o(1))\lambda^4$, and
$$
 \frac{1/6-0.024}{128\cdot0.51^2}>0.00428.
$$
Using $\log|t|\le0.51L$ and absorbing $3N^{-1/2}=o(W^3/L^2)$ proves (2).

## 2. Integrating the large-value kernel

Let $E=\{t\in[-T,T]: |A(t)|>1/2\}$, let
$$
 r=\left\lceil 6L\sqrt l/W^{3/2}\right\rceil,\quad
 H=\lfloor e^{r(W+1)}\rfloor,
$$
and let $\nu_m$ be the mass of $m$ for a product of $r$ prime draws. Unique factorization yields
$$
 H\sum_m\nu_m^2\le H r! (C_1W/Y)^r
 \le \exp((5/7+o(1))r l).
$$
Indeed $\log r=(1/7+o(1))l$ and $\log W=(4/7+o(1))l$.

Write $K(v)=H^{-1}\sum_{m\le H}m^{iv}$. For $|v|\le\sqrt H$, comparing the sum with the integral bounds $|K(v)|$ by
$O((1+|v|)^{-1}+(1+|v|)\log H/H)$, whose integral over this range is $O(\log H)$. For $\sqrt H<|v|\le 2T$ discard the terms up to $H^{0.99}$, and use dyadic intervals with integer bases $M'\ge H^{0.99}/2$ for the rest. On each interval with $|v|<M'$ the phase increments give a bound $O(M'/|v|)$. Otherwise Ford’s Theorem 2 saves at least
$$
 \frac{(\log M')^3}{133.66(\log|v|)^2}
 \ge\left(\frac{0.99^3\cdot36}{133.66\cdot0.51^2}-o(1)\right)r l
 >0.9 r l
$$
in the exponent. The dyadic bases sum to $O(H)$ and $rl=o(\log H)$, giving $|K(v)|\le e^{-0.8rl}$ throughout this latter range.

For the linear map $U:\mathbb C^H\to L^2(E)$ given by $(Uz)(t)=H^{-1/2}\sum_{m\le H}z_m m^{-it}$, the kernel of $UU^*$ is $K(s-t)$. The row and column integrals of its absolute value are bounded by $O(\log H)+|E| e^{-0.8rl}$. The same bound holds for the operator norm by Cauchy–Schwarz. Applying $U$ to $(\sqrt H\nu_m)_m$ gives
$$
 2^{-2r}|E|\le \int_E |A(t)|^{2r}\,dt
 \le e^{(5/7+o(1))rl}\big(O(\log H)+|E|e^{-0.8rl}\big).
$$
Since $\log\log H=O(l)=o(rl)$, absorption gives
$$
 |E|\le e^{0.73rl}.                                                  \tag{3}
$$

## 3. Comparison and count

In Zhang’s Plancherel formula (8), the tail beyond $T$ costs $O(\eta^{-200}T^{-199})=O(P^{-1.49})$ by 100 integrations by parts. The range $|t|\le L^{100}$ costs $O(j^2 L^{300}/N^2)$. In the remaining range proceed in three steps.

* For $|A|\le L^{-200}$ use $a_0=\lceil0.55 k\rceil$. Then $a-a_0\ge0.04 k$ eventually and $Y^{a_0}>T$. The integrated square estimate in Zhang’s §4 costs at most $L^{3k}$ before multiplying by $L^{-400(a-a_0)}$.
* For $L^{-200}<|A|\le1/2$ Zhang’s large-value bound (6) gives measure $\exp(O(S))$. Its proof only uses fixed $C>0$, since the large Gram power there is chosen proportional to $L\sqrt l/W^{3/2}$. The integrand is $O(2^{-2a})$, sufficient as $k/S\to\infty$.
* For $|A|>1/2$ use (2) and (3), together with $|B(t)|\ll1/|t|$ up to $N$ and $|b(t)|\ll1/|t|$. This gives
$$
 O\left(\exp(0.73rl)\left[
    \exp(-0.0084jW^3/L^2)+L^{-100j}\right]\right).
$$
Here $0.73rl\sim4.38 C^{-3/2}S$ and $0.0084jW^3/L^2\sim0.0084\theta C^2 S$. The strict inequality (1) proves the theorem.

For fixed $\alpha>0$, the matching count in [the multiplicity argument](endpoint.md) now holds with deletions of mass $\le e^{-\alpha S}$ and at most $O(P^{1/d}e^{-c' S})$ exceptional centers for $d=1,2$ and some $c'>0$. Indeed the internal deletion costs $e^{-\Omega(j/l^2)}$ with $j/l^2\gg S$ and $j/(l^2 S)\to\infty$. The smoothing loses at most this mass plus the external deletion mass in integral. The polynomial factors in the comparison step have logs $O(l)=o(S)$. In the converse, Markov’s inequality costs $O(S)=o(k)$ in the exponent. For fixed $\theta$ the resulting sharp robust loss is $(12\theta/49) k(l-\log l)^2+O(kl)$.

## 4. A common cutoff for the one-third application

Let $L=\log X$, $l=\log L$, $V=L^{1/3}l^{2/3}$, $W=L^{7/12}l^{5/12}$ and $H=V^2/W$. Here these symbols refer to the **outer** problem. At an auxiliary dyad $P$ put $A=\log P$, $l_A=\log A$. For every $3V\le A\le W$, run the comparison of §§1–3 with
$$
 D=13/2,\qquad w_0=D\sqrt{AH},\qquad
 k=\lfloor(A-\log 2)/w_0\rfloor,\quad w=(A-\log 2)/k,\quad j=\lfloor 2k/5\rfloor.
$$
This replaces the local $L,l,W$ of those sections by $A,l_A,w$. Uniformly outside $O(P e^{-cH})$ exceptional integer centers, there are at least $\sqrt{P}\exp(-O(L^{1/4}l^2))$ distinct even integers in the indicated interval for that center, with all prime factors at most $\exp(1+w)$. In particular $w\le(13/2+o(1))V$.

Here are the changes required for uniformity. We have $w\sim D\sqrt{AH}$ uniformly, $k\asymp\sqrt{A/H}$, and $k$ lies between $L^{1/8+o(1)}$ and $L^{1/4+o(1)}$. Thus $k/H\to\infty$ even at the lower end. The error conditions in §1 hold uniformly since $A l_A/w^2=O(l/H)=o(1)$ and $w^3/A^2=O(H^{3/2}/\sqrt V)=o(1)$. Write $\beta=\log w/l_A$. Then $4/7-o(1)\le\beta\le5/8+o(1)$. In §2 the length of the Gram vector is $\lfloor e^{r(w+1)}\rfloor$ with $r=\lceil 6A\sqrt{l_A}/w^{3/2}\rceil$. It is distinct from the outer parameter $H$. We have $\log r/l_A=1-3\beta/2+o(1)$ uniformly, so $r\to\infty$ and $(\log r+\log w)/l_A\le5/7+o(1)$. This suffices for the same $0.73$ estimate. The intermediate-frequency measure from the older argument is at most $\exp(O(H))$ by using $10^5$ in place of 6 in $r$. In fact $A^{1/4} l_A^{3/2}/H^{3/4}\le ((7/12)^{3/2}+o(1))H$, as $W^{1/4}l^{3/2}=H^{7/4}$.

The two competing terms of §3 now satisfy
$$
 0.73 r l_A\le\big(4.38(7/12)^{3/2}D^{-3/2}+o(1)\big)H,\qquad
 0.0084 j w^3/A^2=\big(0.0084(2/5)D^2+o(1)\big)H .
$$
The first coefficient is below $0.12$, the second above $0.14$. Hence the mean-square error is $O(e^{-cH})$. For counting, it suffices to discard integer tuples with total prime multiplicity over the integer slots greater than $C_0 j l_A$ for a large fixed $C_0$. As in [the elementary deletion argument, §4](auxiliary.md), the discarded mass is at most $e^{-jl_A}$ and the log multiplicity loss is $O(k l_A^2)=O(L^{1/4}l^2)$. The same center covering proves the assertion. This argument uses the near-unit constant of §1 and the integrated bound of §2 together. Using the coarse constants from the original pointwise argument would not justify $D=13/2$.
