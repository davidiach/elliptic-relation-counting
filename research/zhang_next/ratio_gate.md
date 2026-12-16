# A sharp obstruction for gates built only from scalar ratios

For an elliptic net the regular quotient obeys $W_{av}=C_{a,v}W_v$. At a zero of $W_v$, an odd positive multiplier gives $C_{a,v}=aX_v^{(a^2-1)/2}$ by [Zhang §3](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex). A tempting shortening strategy compares several paths of small multipliers between the same scalar residues. This note gives an exact limitation on proofs of cancellation using just ratios. Additional elliptic-net identities, including the additive identity used by Zhang, can fall outside this model.

## Model

Let $M>2$, let $k$ be a field and let $V$ be a subset of $(\mathbb Z/M\mathbb Z)^\times$. A directed edge $e$ from $r$ to $s$ carries an integer $a_e$ with $a_e r\equiv s\pmod M$ and $1\le |a_e|\le Y$, for $Y>1$. Loops, repeated edges and negative multipliers are allowed. Take a polynomial $F(z,X)$ over $k$ in vertex variables $z_r$ and edge variables $X_e$. Fix arbitrary nonzero constants $g_r$. Require both

- $F(z,(z_s/z_r)_{e:r\to s})=0$ as a Laurent polynomial in independent nonzero $z_r$.
- $F(0,(a_e g_s/g_r)_{e:r\to s})\ne0$.

The $g_r$ allow nonzero changes of normalization at the hit. Additional coefficients may be left as free parameters whenever the first identity is formal in them. Requiring it over all nonzero assignments in an infinite field is equivalent. Over a finite field of size $q$, the same argument works if the degree in $z$ plus twice the total degree in $X$ is less than $q-1$. Indeed the Laurent powers at each vertex then have width less than $q-1$, so evaluation on the torus is injective by univariate interpolation, one variable at a time.

## Necessary length

**Theorem.** Two pure edge monomials $X^m,X^n$ of $F$ with nonzero coefficients have equal directed incidence vector and distinct integer products
$$
 A_m=\prod_e a_e^{m_e},\qquad A_n=\prod_e a_e^{n_e},\qquad A_m\equiv A_n\pmod M .
$$
They can be chosen with $A_m\ne A_n$ in $k$. Consequently some pure edge monomial has at least $\lceil\log_Y(M/2)\rceil$ factors counted with multiplicity. For positive multipliers the bound improves to $\lceil\log_Y(M+1)\rceil$.

**Proof.** Scale every $z_r$ by the same indeterminate. The edge ratios stay fixed. Taking the constant term of this identity leaves the torus identity for $F(0,X)$. Let $\partial m$ count incoming multiplicities minus outgoing multiplicities at each vertex. Write $c_m$ for the coefficient of $X^m$ in $F(0,X)$. Since $X^m$ becomes $z^{\partial m}$ on the torus, we have
$$
 \sum_{\partial m=u} c_m=0
$$
for every $u$. At the hit the same sum becomes $g^u\sum_{\partial m=u}c_m A_m$. At least one such sum is nonzero, so two products in that fibre differ in $k$. Multiplication of the edge congruences gives
$$
 A_m\equiv\prod_{r\in V} r^{(\partial m)_r}\pmod M ,
$$
since all vertices are units. Thus their difference is a nonzero integer multiple of $M$. One absolute value is at least $M/2$, or at least $M+1$ if both are positive. Since $|A_m|\le Y^{\sum_e m_e}$ this proves the bound.

Conversely, any two such monomials with equal incidence and different products in $k$ give a valid gate by subtraction. For integer $Y>1$, $M=Y^h-1>2$ and characteristic prime to $M$, take the cycle
$1,Y,\ldots,Y^{h-1},1$ modulo $M$, with each multiplier $Y$. The product of its edge variables minus one attains the positive bound $h$ exactly.

## Consequence for the cost estimate

If $\log_2 M=n-o(n)$ and $\log_2 Y\sim\sqrt{n\log_2 n}/c$, the lower bound is $(c-o(1))\sqrt{n/\log_2 n}$. Thus multiple paths and arbitrary polynomial cancellation in this ratio model cannot reduce the leading number of quotient factors per expanded monomial. This counts factors. It imposes no claim that their simultaneous evaluation needs that many windows. The hypothesis of independent vertex values is stronger than vanishing on the actual finite set of elliptic-curve inputs.

## A related count for integer determinant gates

The determinant construction in [Zhang’s matrix note, §2](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/new-support.md) also has a direct counting restriction. This argument uses its integer determinant, without assuming independent vertex values.

Suppose $A$ is an integer $s$ by $s$ matrix, $|\det A|=M$, and each entry is given as a signed sum of path increments. For every increment, allow a further signed additive expansion into products of small multipliers of absolute value at most $Y$. This allows subtraction, reordering and the usual base-$Y$ telescoping expansion. In the integer determinant expansion let $N$ be the number of signed products and $h$ the largest number of nontrivial multipliers (absolute value greater than one) in any one product. Then
$$
 M\le N Y^h,\qquad h\ge\frac{\log_2 M-\log_2 N}{\log_2 Y}.
$$
Indeed expand by permutations, distribute the sums and apply the triangle inequality. If there are $m_i$ products across all entries of row $i$, then $N\le\prod_i m_i$ because choosing one product per row fixes the columns. For example $s=O(\sqrt n)$ and $m_i=n^{O(1)}$ imply $\log_2N=o(n)$. More generally any $N=2^{o(n)}$ yields the same leading lower bound on $h$ as above.

In the direct path construction each chosen multiplier contributes its regular quotient through composition, while the other factors are ordinary nets. The count applies to this expansion and to pruning that preserves the signed integer sum. An argument using only equality modulo the input characteristic, different algebraic identities for the gates, or joint evaluation without expanding products can evade it.

## Horizontal torsion gives a quotient count over the field

The preceding integer count does not address cancellations modulo the characteristic. A separate count applies to gates retaining the horizontal torsion test in [Zhang’s matrix note, §1](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/new-support.md). This uses the same cusp idea as [Zhang’s ordinary theta obstruction](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/ordinary-obstruction.md).

Let $\Gamma$ be a subgroup of a split torus over an algebraically closed field, of order $M$ prime to the characteristic. Suppose a Laurent series $F(Z,t)$ vanishes identically at every point of $\Gamma$ except the identity, where it has order $m$. Let it be a sum of $N$ terms. Each term is an ordinary Laurent monomial, times a scalar series of order at least $-\Delta$, times at most $r$ factors, at most $h$ of which are quotients. A factor is $\Theta(V,t)$ or $H_b(V,t)=\Theta(V^b,t)/\Theta(V,t)$ with $1\le b\le Y$, where $V$ is a Laurent monomial times a scalar power-series unit. Put $D=m+\Delta$. Then

$$
 M\le N Y^h(2D+2)^r .
$$

Indeed $[t^m]F$ is a nonzero multiple of the delta function on $\Gamma$. Its Fourier coefficient at every character is nonzero, so it needs at least $M$ distinct Laurent monomials. Each factor need only be known through order $D$. Write $J(V,t)=\Theta(V,t)/(1-V)$. By the triple product, the coefficients of $J(V,t)$ and $1/J(V,t)$ at order $j$ have Laurent powers in $[-j,j]$, since each unit of absolute Laurent power costs at least one unit of order. Thus

$$
 H_b(V,t)=(1+V+\cdots+V^{b-1})J(V^b,t)/J(V,t)
$$

has at most $b(2D+1)$ possible powers through that order. Likewise $\Theta=(1-V)J$ has at most $2D+2$. Substituting the scalar unit times a monomial cannot enlarge this count. Multiplying the bounds yields the claim.

For $N=2^{o(n)}$, $r=O(\sqrt n)$ and $D=n^{O(1)}$, the overhead has logarithm $o(n)$. This forces $h\ge(1-o(1))\log_Y M$ if $\log_2 M=n-o(n)$. In particular the matrix gate has $m=0$ under Zhang’s nodal hypotheses. The result covers rewritings in the displayed class preserving that horizontal test, including ones only valid in the coefficient field. It does not cover identities valid only at the input points or terms with large negative orders.
