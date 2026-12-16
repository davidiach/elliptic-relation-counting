# An exponential exceptional-set estimate at the four-sevenths endpoint

This is a quantitative refinement of [Zhang's four-sevenths argument, §§1–5](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/four-sevenths.md). We keep its endpoint parameters and track the saving before it is weakened to an inverse power of the logarithm. The main analytic inputs are [Ford, Theorem 2](https://arxiv.org/pdf/1910.08209#page=4), [Theorem 3](https://arxiv.org/pdf/1910.08209#page=6) and [Lemma 5.1](https://arxiv.org/pdf/1910.08209#page=42). This is a written argument.

## Statement

Let $P$ tend to infinity and use natural logarithms. For each fixed $C\ge10^8$ put
$$
 L=\log P,\quad l=\log L,\quad S=L^{1/7}l^{6/7},\quad
 W_0=C L^{4/7}l^{3/7},\quad
 k=\lfloor (L-\log 2)/W_0\rfloor,\quad W=(L-\log2)/k,\quad Y=e^W.
$$
For each fixed $\alpha>0$ there is $c>0$ such that, except for $O(P e^{-cS})$ integers $x\in[P,2P]$, there are at least
$$
 \sqrt P\exp(-O(k l^2))
$$
distinct even integers $h$ with
$$
 x+1<h<x+1+\tfrac12\sqrt x,\qquad
 \text{every prime divisor of }h\text{ at most }eY.
$$
One may discard an arbitrary set of ordered product tuples of probability at most $e^{-\alpha S}$ under the distribution below. The discarded set must be fixed before varying the centers. Among centers $x=p^2$ with $p$ prime at most $O(\sqrt P e^{-cS})$ are exceptional. In particular at least $\gg P/L$ primes $x$ satisfy the assertion by the prime number theorem.

The center estimates apply separately to each choice of discarded set. More generally, if its mass is $\delta$, the exceptional fractions relative to $P$ and $\sqrt P$, respectively, are $O(e^{-c_0 S}+\sqrt k\,\delta)$ for some $c_0>0$. An inverse-power deletion allowance does not give the asserted exponential saving by this argument.

## 1. The two distributions

Put $j=\lfloor k/4\rfloor$, $a=k-j$. Of the $k$ independent factors $D_i$ in $h=2\prod_i D_i$, take the first $a$ from the primes with $\log(D_i/Y)$ in $[-1,-1/2]$ or $[1/2,1]$. Choose uniformly within each interval and mix so that the mean log offset is zero. Each atom has mass $O(W/Y)$ by the prime number theorem. The sum $Z$ of these offsets has variance at most $k$. With probability at least $3/4$ it lies within $2\sqrt k$ of zero. Cover this range by a bounded number of intervals of radius $\sqrt j$ to get $|z_0|\le 2\sqrt k$ with $\Pr(|Z-z_0|\le\sqrt j)\gg1$.

Write $\mu=2\log 2-1$ and $N=\lfloor Y e^{-\mu-z_0/j}\rfloor$. The remaining $j$ factors are uniform integers in $(N,2N]$. All factors lie between $Y/e$ and $eY$ for large $P$. The comparison law replaces each final factor with $NU$, where $U$ is continuous uniform on $[1,2]$. Denote the characteristic functions of one log offset for the prime, integer and continuous factors by $A(t),B(t),b(t)$, using $e^{-itx}$. Then the laws of $\log(h/P)$ have transforms $A^aB^j$ and $A^a b^j$.

The comparison density on $[-1,2]$ is bounded below by a positive constant times $k^{-1/2}$. Indeed $\log U-\mu$ has positive variance, and its characteristic function $f$ has modulus strictly below one away from zero and decays as $O(1/|t|)$. The functions $f(t/\sqrt j)^j$ converge in $L^1$ to the corresponding Gaussian transform. Use a Gaussian majorant up to $c_1\sqrt j$ by Taylor expansion, then geometric decay up to $C_1\sqrt j$ by compactness, and integrate the power bound for $C_1$ sufficiently large. Fourier inversion gives a density $\gg j^{-1/2}$ on $[-3\sqrt j,3\sqrt j]$ for the sum of the centered variables. The shift of the continuous sum has mean $-z_0+O(j/Y)$, so restricting to the positive-mass event for $Z$ gives the claim.

## 2. Two bounds on frequencies

Take $T=P^{7/10}$. We first justify the near-unit estimate
$$
 |B(t)|\le \exp(-10^{-8}W^3/L^2)\qquad (N\le |t|\le T).          \tag{1}
$$
This precision matters because $W^3/L^2\to0$. For $\lambda=\log |t|/\log N$ in $[1,1000]$, Ford's Theorem 2 gives the result directly. Ford's shifted sum may be taken to shift zero by continuity of a finite sum. For $\lambda>1000$, set $d=\lceil2\lambda\rceil$, $M=\lfloor N^{1/4}\rfloor$, $u=4d^2$, $D=d(d+1)/2$. Use Lemma 5.1 with both lengths $M$, both moment orders $u$, the full second set $[1,M]\cap\mathbb Z$, and all powers $1$ through $d$. After division by $N$ its first two terms total at most $3N^{-1/2}$, since $|t|=N^\lambda$ and $d\ge2\lambda$. The last term, raised to $2u^2$, is
$$
 (5u)^d M^{-4u+D}J_{u,d}(M)^2\prod_{i=1}^{d} V_i,
 \qquad
 V_i=\min\left(2uM^i,4+\frac{u|t|M^i}{\pi iN^i}
                   +\frac{4\pi i(2N)^i}{u|t|M^i}\right).
$$
Here $i$ is the positive integer index. The second assertion of Ford's Theorem 3 applies since $d\ge200$ and yields
$J_{u,d}(M)\le d^{3d^3}M^{2u-D+0.001d^2}$ by bounding the extra even powers above its specified moment trivially. For $5\lambda/4\le i\le3\lambda/2$, the three terms of the second bound for $V_i/M^i$ save powers $i/4$, $i-\lambda$ and $\lambda-i/2$ of $N$, each at least $\lambda/4$, up to factors $\exp(O(d+\log d))$. Thus at least $\lambda/5$ indices satisfy $V_i/M^i\le N^{-\lambda/5}$. Use $2u$ for the remaining ratios. Because $\sum i=D$, the logarithm before taking the root is at most
$$
 (-\lambda^2/25+0.002d^2/4)\log N+O(d^3\log d)
 \le -0.03\lambda^2\log N.
$$
Indeed $d\le3\lambda$ and $d\log d/\log N=O(Ll/W^2)=o(1)$. Now $2u^2\le2592\lambda^4$, so the root is at most $\exp(-10^{-5}\log N/\lambda^2)$. Since $\log N=W+O(1)$ and $\log |t|\le0.7L$, the slack absorbs $3N^{-1/2}=o(W^3/L^2)$, proving (1). For $1\le |t|<N$ the separate estimate $|B(t)|\ll 1/|t|$ follows from monotone phase increments $|t|\log(1+1/m)$ in $[|t|/(3N),1]$, by summation by parts. Direct integration gives $|b(t)|\ll 1/|t|$ for $|t|\ge1$.

For the other bound put
$$
 r=\left\lceil10^5 L\sqrt l/W^{3/2}\right\rceil,\quad
 H=\lfloor e^{r(W+1)}\rfloor,\quad D_0=e^{1000rl}.
$$
Then
$$
 \operatorname{meas}\{t\in[-T,T]:|A(t)|>L^{-200}\}\le e^{1500rl}.     \tag{2}
$$
To check this, let $\nu_m$ be the mass of an $r$-fold product of prime factors. Unique factorization gives $H\sum\nu_m^2\le H\max\nu_m\le H r! (C_2 W/Y)^r\le e^{4rl}$ for an absolute $C_2$. For $D_0\le|v|\le2T$ the sum of $m^{-iv}$ up to $H$ divided by $H$ has modulus at most $e^{-800rl}$. For $|v|\le\sqrt H$ integral comparison gives $O(1/|v|+(1+|v|)\log H/H)$. For larger $|v|$ discard $m\le H^{1/4}$, and use dyadic intervals with integer starts $M'\ge H^{1/4}/2$. On intervals with $|v|<M'$ apply the phase increment bound, and otherwise apply Ford's Theorem 2. The latter saves at least
$$
 \frac{(\log M')^3}{133.66(\log |v|)^2}
 \ge \frac{(rW)^3}{10^5L^2}\ge 10^5 rl
$$
in the exponent. The interval lengths sum to $O(H)$, and $rl=o(\log H)$. For a maximal $D_0$-separated family of $J$ large-value frequencies, the Gram matrix of the unit vectors $(m^{it}/\sqrt H)_{m\le H}$ has norm at most $1+Je^{-800rl}$. Testing it on $(\sqrt H\nu_m)_m$ gives $Je^{-400rl}\le e^{4rl}(1+Je^{-800rl})$, whence $J\le 2e^{404rl}$. Covering by intervals of radius $D_0$ proves (2).

## 3. Keeping the exponential saving

Let $\eta=1/(64\sqrt P)$ and fix a nonnegative smooth $\psi$ of integral one supported in $(1,2)$. Smooth each law by averaging $\eta^{-1}\psi((\log(h/P)-z)/\eta)$ and call the results $F(z)$ and $G(z)$ in discrete and continuous order. On $[0,\log2+\eta]$, $G\gg1/\sqrt k$. Plancherel bounds $\int|F-G|^2$ by a constant times
$$
 \int_{\mathbb R}|\widehat\psi(-\eta t)|^2 |A(t)|^{2a}
                  |B(t)^j-b(t)^j|^2\,dt .
$$
For the four ranges use the following estimates.

* Beyond $T$, ten integrations by parts give $O(\eta^{-20}T^{-19})=O(P^{-3.3})$.
* Up to $|t|\le L^{100}$ the Riemann sum error $|B-b|\ll(1+|t|)/N$ gives $O(j^2 L^{300}/N^2)=\exp(-2W+O(l))$. The polynomial cutoff already suffices because the Riemann sum error retains the factor $N^{-1}$.
* In the remaining range with $|A|\le L^{-200}$, set $a_0=\lceil0.71 k\rceil$. Then $a-a_0\ge0.03k$ for large $k$. For products up to $U_*=(eY)^{a_0}>T$ the largest atom is at most $a_0!(C_2 W/Y)^{a_0}$. Expanding the integrated square gives $\int_{-T}^T|A|^{2a_0}\ll(T+U_*\log(2U_*))\max_m\Pr(m)\le L^{3k}$, by $|\log(m/n)|\ge|m-n|/U_*$. The contribution is $O(L^{-9k})$.
* Where $L^{100}<|t|\le T$ and $|A|>L^{-200}$, apply (2) and the two separate bounds for $B$. The cost is at most
$$
 O\left(e^{1500rl}\left(e^{-10^{-8}jW^3/L^2}+L^{-100j}\right)\right).
$$
Here $j/r\to\infty$ and
$$
 1500rl\sim 1.5\cdot10^8 C^{-3/2} S,\qquad
 10^{-8}j W^3/L^2\sim(10^{-8}/4)C^2 S.
$$
The second coefficient exceeds the first for $C\ge10^8$. Also $W/S\to\infty$ and $kl/S\to\infty$. Thus $\int|F-G|^2\ll e^{-c_2 S}$ for an absolute $c_2>0$ once $P$ is sufficiently large in terms of fixed $C$.

## 4. Deletion, multiplicity and intervals

For a uniform integer factor $D_i$, writing $\Omega$ for the number of prime factors counted with multiplicity,
$$
 \mathbb E(3/2)^{\Omega(D_i)}
 \le 2\prod_{p'\le eY}(1-3/(2p'))^{-1}\le L^{O(1)}
$$
where the product is over primes. For instance the usual bound $\sum_{p'\le z}1/p'=O(\log\log z)$ follows by partial summation from the prime number theorem. By independence and Markov's inequality, deleting tuples with $\sum_{i>a}\Omega(D_i)>C_3jl$ costs at most $e^{-jl}$ for a sufficiently large absolute $C_3$. This is $o(e^{-c_2 S})$. Perform this deletion and any external deletion **after** the Fourier estimate. For the unnormalized remaining smoothing $F_1$, positivity gives $\|F-F_1\|_1\le e^{-jl}+\delta$. Chebyshev and Markov then bound the measure where $F_1<c_3/\sqrt k$ in $[0,\log 2+\eta]$ by
$$
 O\big(k e^{-c_2 S}+\sqrt k(e^{-jl}+\delta)\big)
   =O(e^{-c_0 S}+\sqrt k\,\delta).
$$
Here $c_3$ is chosen smaller than half the density lower-bound constant, and $\log k=O(l)=o(S)$.

Each remaining product $h/2$ has at most $k^{a+C_3jl}$ ordered factorizations by assigning its labeled prime factors to positions. Each tuple has mass at most $(C_4 W)^k e^{-kW}$, so an individual $h$ has mass at most $P^{-1}e^{O(kl^2)}$. Any $z\in[\log(x/P),\log(x/P)+\eta/4]$ with $F_1(z)\ge c_3/\sqrt k$ therefore gives at least $\sqrt P e^{-O(kl^2)}$ distinct integers and all obey $xe^\eta<h\le xe^{9\eta/4}$. For large $P$ these lie strictly between $x+1$ and $x+1+\sqrt x/2$. For a bad center the entire interval of length $\eta/4$ must lie in the exceptional set. These intervals have overlap $O(\sqrt P)$ for integer centers and $O(1)$ for square centers by their spacing. Division by their length proves the claimed counts.

## 5. Uniform variant for an interval of auxiliary sizes

In this section reset the notation. Let $L=\log X$, $l=\log L$ and put
$$
 W=L^{7/12}l^{5/12},\quad V=L^{1/3}l^{2/3},\quad
 H=V^2/W=L^{1/12}l^{11/12}.
$$
For **every** $A=\log P$ with $10^9 V\le A\le W$, write $l_A=\log A$ and take
$$
 w_0=10^8\sqrt{AH},\qquad k=\lfloor (A-\log2)/w_0\rfloor,
 \qquad w=(A-\log2)/k.
$$
Uniformly in this interval, except for $O(P e^{-cH})$ integer centers $x\in[P,2P]$, there are at least
$$
 \sqrt P\exp(-O(L^{1/4}l^2))
$$
even integers in the open interval of the statement whose prime factors are at most $e^{1+w}$. The square-center exception is $O(\sqrt P e^{-cH})$. External deletion of probability $\le e^{-\alpha H}$ is allowed for fixed $\alpha>0$, with $c>0$ depending at most on $\alpha$. Since $w_0\le10^8 V$ and $w/w_0=1+o(1)$ uniformly, the common smoothness cutoff $e^{2\cdot10^8 V}$ suffices.

To verify uniformity, substitute $A,l_A,w,e^w$ for the local $L,l,W,Y$ of §§1–4. In that proof the letter $H$ used for the length of a Gram vector in §2 means $\lfloor e^{r(w+1)}\rfloor$ and is independent of the present global $H$. Here $k\sim10^{-8}\sqrt{A/H}$ uniformly, between $L^{1/8+o(1)}$ and $L^{1/4+o(1)}$ at the two ends. In particular $k\to\infty$, $kl_A/H\to\infty$, and $kl_A^2=O(L^{1/4}l^2)$. Also $w/H\to\infty$, $w=o(A)$ and $Al_A/w^2=O(l/H)=o(1)$. The near-unit proof of (1) is uniform since $w^3/A^2=O(H^{3/2}/\sqrt{10^9 V})=o(1)$, while its inverse grows only polynomially in $L$.

The two key quantities in the large-value estimate satisfy
$$
 \begin{aligned}
 r l_A
 &\le l_A+(1+o(1))10^{-7} A^{1/4}l_A^{3/2}/H^{3/4}
 \le l_A+(1+o(1))10^{-7}H,\\
 10^{-8}j w^3/A^2&=(1+o(1))\, (10^8/4)H .
 \end{aligned}
$$
The first line uses $W^{1/4}l^{3/2}=H^{7/4}$, and the second uses $j=\lfloor k/4\rfloor$. Hence $r=o(k)$, $rw=o(A)$, and after the $1500$ multiplier of (2) there is still a fixed positive saving on the $H$ scale. The cutoff $l_A$ appears in §3 through $A^{100}$, giving small-frequency cost $\exp(-2w+O(l_A))$. The other two tails there cost $O(P^{-3.3}+\exp(-9kl_A))$. The internal deletion cost $\exp(-jl_A)$ and all polynomial factors from the exceptional-set estimate are also absorbed uniformly. These comparisons prove the variant, without treating the constant $C$ in the fixed-parameter theorem as a variable.
