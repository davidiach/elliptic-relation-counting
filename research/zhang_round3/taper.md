# How many full residue layers shrink a carry?

A possible way to share short digit tables is to put a few independent modular layers between two blocks, with decreasing radices. A final interval could then handle the carry from the first block. The joint Gaussian interval bound charges roughly one group per logarithmic scale per axis. To reduce that exponent by a fixed fraction, one would want the carry bounded by $2^{n^\delta}$ for some fixed $0<\delta<1/2$.

The following limitation applies to full shells of the usual modular index size. The proof also allows scalar reordering implemented by actual isometries. It complements [Zhang’s primitive shell bound](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/primitive-shells.md). No assertion concerns the shortest possible weighted table, supports after pruning zero weights, correlated corrections across layers, or the complexity of discrete logarithms.

## Model and conclusion

A layer of radix $B\ge 2$ uses an even integral Euclidean lattice $\Lambda$ of rank $r$ with $Q(v)=\|v\|^2/2$. Let $f:\Lambda\to\mathbb Z^d$ be linear and surjective modulo $B$. Set $L=\ker(f\bmod B)$. Let $N$ be the level of $L$, meaning that $NQ(w)$ is integral for every $w\in L^\vee$ and $N$ is minimal. Polarization gives $N L^\vee\subset L$. Since $\Lambda\subset L^\vee$, we have $B\mid N$.

Let $\Delta$ be any subgroup of units modulo $B$ such that each $u\in\Delta$ is realized by a lattice isometry $g$ of $\Lambda$ satisfying $f(gv)\equiv u f(v)\pmod B$. For a fixed $c>0$, take a shell bound

$$
H\ge cN\varphi(B)/|\Delta|.
$$

This includes the ordinary weight-times-index cutoff on the subgroup of $\Gamma_0(N)$ whose upper left entry modulo $B$ belongs to $\Delta$, up to constants and rounding. Indeed its index is $N\prod_{p\mid N}(1+1/p)\varphi(B)/|\Delta|$. The reduction on upper left entries is onto, by first lifting a unit to a unit modulo $N$ and using lower left entry $N$. The choice $\Delta=\{1\}$ always works.

For an input $y\in\mathbb Z^d$ pass to $y'=(y-f(v))/B$ for **every** $v$ with $Q(v)\le H$ and $f(v)\equiv y\pmod B$. Assume every residue has a representative in the shell. Use $m$ such layers, with parameters allowed to vary. Suppose $r\le n^{O(1)}$ and $r/d\le(\log n)^{O(1)}$ uniformly. Assume every final first coordinate has absolute value at most $U=2^{n^\delta}$. Either the initial set contains a line of $2^{\Omega(\sqrt n)}$ consecutive integer points along the first coordinate, or the initial set is nonempty and some layer already has $\log B=\Omega(\sqrt n)$. The second condition permits a single fixed input.

**Theorem.** With base-two logarithms,

$$
m\ge \left(\frac{1/2-\delta}{\log_2 3}-o(1)\right)\log_2 n.
$$

In particular, for $d\asymp\sqrt{n/\log n}$, the layer ranks alone would total $\Omega(\sqrt{n\log n})$. The usual $O(\sqrt n)$ total dimension budget cannot achieve this taper under the displayed assumptions.

## Scalar symmetries

Write $R=r/d$. Then

$$
|\Delta|\le (8R^4)^{\omega(B)},
$$

where $\omega$ counts distinct prime divisors. We prove this uniformly even for prime powers. Fix $p^e\parallel B$. Each realizing isometry has finite order since the isometry group of a positive definite lattice is finite. Its rational characteristic polynomial is a product of cyclotomic polynomials.

Take a scalar whose reduction generates the image modulo $p$, of order $t$. The characteristic polynomial of $g$ modulo $p$ has this scalar as a root of multiplicity at least $d$ by the scalar quotient $f$. A factor $\Phi_a$ can contribute only if $a=tp^j$, and then its contribution per copy is $\varphi(p^j)$, interpreted as one at $j=0$. This follows by reducing the cyclotomic identity for $\Phi_{tp^j}$ modulo $p$. Comparing with the rational degree gives $d\varphi(t)\le r$.

Next take a scalar $u\equiv1\pmod p$ of maximal order $p^k$ in the image kernel modulo $p^e$. If $k>0$, we claim $d\varphi(p^k)\le r$. Decompose the rational space by the cyclotomic factors of its realizing $g$. Take the sum of all components except those of order $p^j$ with $j\ge k$, and intersect with $\Lambda$ to obtain $W$. This sublattice is killed by

$$
(g^{p^{k-1}}-1)\prod_a\Phi_a(g),
$$

where the product uses all distinct occurring orders $a$ that are not powers of $p$. Each $\Phi_a(u)$ in the product is a $p$-unit. Also $u^{p^{k-1}}-1$ is nonzero modulo $p^e$. Applying $f$ shows $f(W)\equiv0\pmod p$. Thus $\Lambda/W$ still surjects onto the $d$-dimensional trivial module over $\mathbb F_p$.

Filter $\Lambda/W$ by intersecting with successive rational sums of the remaining components. Each graded lattice of order $p^j$ has characteristic polynomial $\Phi_{p^j}^{h_j}$. On it, $g-1$ has determinant of absolute value $p^{h_j}$ since $\Phi_{p^j}(1)=p$. Modding out by $g-1$ and by $p$ therefore gives dimension at most $h_j$. Dimensions of these quotients are subadditive under extensions, so $d\le\sum_j h_j$. Rational degrees give $r\ge\sum_j h_j\varphi(p^j)\ge d\varphi(p^k)$, proving the claim.

There are at most $2p^k$ units congruent to one modulo $p$ and killed by the power $p^k$ modulo $p^e$. For odd $p$ this follows by increasing the valuation of $u-1$ by one at every $p$th power. For $p=2$ choose the sign making the unit one modulo four and apply the same argument, with $e\le2$ immediate. The elementary inequality $\varphi(a)^2\ge a/2$ follows prime power by prime power. Hence the image size modulo $p^e$ is at most $2t p^k\le8R^4$, including $k=0$. Multiplication over primes proves the bound.

Consequently for $\log B\ge n^\delta$, uniformly,

$$
\log (\varphi(B)/|\Delta|)\ge (1-o(1))\log B.
$$

Indeed $\varphi(B)\ge B/2^{\omega(B)}$ and $\omega(B)=O(\log B/\log\log B)$ by the factorial bound on the product of distinct primes.

## Variation surviving every suffix

The covering radius of $L$ is at most $5r\sqrt N$. Here is an elementary estimate using Poisson summation. The dual minimum is at least $1/\sqrt N$ by the level condition. Packing gives at most $(2j+3)^r$ dual points of norm below $(j+1)/\sqrt N$. For $t=10rN$ the nonzero dual Gaussian mass at parameter $t$ is at most $\sum_{j\ge1}(2j+3)^r e^{-10\pi rj^2}<1/4$. Thus every shifted sum $\sum_{v\in L}\exp(-\pi\|v-x\|^2/t)$ lies between $3/4$ and $5/4$ times $t^{r/2}/\operatorname{covol}(L)$, likewise at $2t$. If all distances exceeded $\sqrt{2rt}$, the first sum would be bounded by $e^{-\pi r}$ times the second, a contradiction.

At layer $i$ let $T=\prod_{j>i} B_j$ be the product of the subsequent radices. Write $a$ for the Euclidean vector representing the first coordinate of $f$. Since $a/B\in L^\vee$ is nonzero, $\|a\|\ge B/\sqrt N$. Fix any reachable input and any coset $v_0+TL$ inside the required residue. If

$$
5Tr\sqrt N\le \sqrt H/4,
$$

choose two points of this coset within $\sqrt H/4$ of $\pm\sqrt H\, a/\|a\|$. Both are permitted and their first projected coordinates differ by at least $\sqrt H\,\|a\|$. The outgoing vectors agree modulo $T$ in every coordinate, so both can use the same subsequent representatives. Their final first coordinates differ by at least $\sqrt{H/N}/T$. Consequently $2UT\ge\sqrt{H/N}$. If the displayed covering inequality fails, then $20Tr>\sqrt{H/N}$ already. Either way,

$$
\sqrt{c\varphi(B)/|\Delta|}\le (2U+20r)T.
$$

Writing $S_i=\sum_{j\ge i}\log B_j$, this gives $S_i\le(3+o(1))S_{i+1}+O(n^\delta)$ by the scalar estimate when $\log B_i\ge n^\delta$. For smaller radices this recurrence holds directly. Thus $S_1\le (3+o(1))^m O(n^\delta)$.

If some layer already has $\log B=\Omega(\sqrt n)$, then $S_1=\Omega(\sqrt n)$ immediately. Otherwise on the initial line, points congruent modulo $\prod_i B_i$ may use identical representatives throughout. Their final first coordinates are distinct. Hence the line has at most $(2\lfloor U\rfloor+1)2^{S_1}$ points. This forces $S_1=\Omega(\sqrt n)$ and proves the theorem.

## The factor three is attained for range reduction

Suppose all inputs have maximum norm at most $2^h$ with $h\asymp\sqrt n$. The standard Gaussian integer layers show that the coefficient of $\log n$ is sharp for this range problem. Take $A$ even with $\log A=h/3+O(1)$ and $B=A^2+1$. Use $Q=\sum_j (v_j^2+w_j^2)$ and $f_j=v_j+Aw_j$ in rank $2d$. Each two-dimensional kernel has orthogonal basis $(1,A),(-A,1)$, so $N=4B$. Take $H=\lfloor 4dB^2/3\rfloor$ and $\Delta=\{1\}$. This includes every residue using balanced $v_j$ and zero $w_j$. The range calculation only needs the full shells. For a table on these shells, [Zhang’s residue construction](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex) uses precisely this cutoff.

Every outgoing coordinate has absolute value at most
$$
2^h/B+\sqrt{H/B}\le 2^{h/3+O(\log n)}.
$$
Taking the new logarithmic bound for $h$ at each iteration gives $h_m\le h_0/3^m+O(\log n)$. Choosing $m=((1/2-\delta)/\log_2 3)\log_2 n+O(1)$ with a sufficiently large additive constant reaches $h_m\le n^\delta$. This controls ranges only. The cost of the resulting dimension remains an obstacle.
