# A character obstruction to direct carries in repeated radial shells

The [independent-carry obstruction](carry-independence.md) concerns equality for each fixed low output. The weaker requirement for two consecutive blocks is equality only after the carry is added to the high label. The following argument rules out that weaker requirement too for products of ordinary short radial layers with a repeated radix. It does not rule out more general digit constructions.

## Statement

Let $A\ge2$ be even, $B=A^2+1$, $g\ge2$, $U=B^g$, and $h\ge5$. Use $h$ low and $h$ high coordinates. At each layer $0\le j<g$ take the finite Laurent polynomial
$$
 F_j(X,Z)=\sum_{v,w\in\mathbb Z^{2h}}c_{j,\|v\|^2+\|w\|^2} X^x Z^y,
 \qquad (x,y)=v+Aw ,
$$
where $X^x=\prod_i X_i^{x_i}$ and similarly for $Z$. The shell weights are rational, may have either sign, and may differ by layer. Define $R_j=\max\{r:c_{j,r}\ne0\}$, discarding the trivial case of an identically zero factor. Suppose
$$
 2\sqrt{BR_j}<\varphi(B^2)\quad(0\le j<g),\qquad
 2\sqrt{R_0/B}+A+1/B < A^2/4.                                  \tag{1}
$$
In particular this holds eventually when $B\to\infty$ and all $R_j\le B^{2+o(1)}$, uniformly in the layers. This includes the cutoff $O(hB^2)$ of [Zhang’s common shell identity](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex) when $h=B^{o(1)}$. Indeed $\varphi(N)\ge N/(1+\log_2 N)$, by ordering the distinct prime divisors and bounding the $i$th from below by $i+1$.

**Theorem.** The product
$$
 G(X)=\prod_{j=0}^{g-1} F_j(X^{B^j},X^{UB^j})
$$
cannot have constant nonzero total coefficient on every residue vector modulo $U^2$. No assumption of exact normalization at individual layers is needed.

This is precisely the uniformity required when the low output $\sum_j B^jx_j$ and high output $\sum_j B^jy_j$ represent a single vector by adding $U$ times the high output to the low output. Reducing the sum modulo $U^2$ already includes all carries between the blocks.

## Proof

If the asserted uniformity held, $G(1)\ne0$ and $G(\xi)=0$ for every nontrivial $\xi\in\mu_{U^2}^h$, by finite Fourier inversion. Thus every factor has nonzero mass $F_j(1,1)$. Choose $\xi_1$ primitive of order $UB$. For $2\le i\le h$ we shall choose $\xi_i\in\mu_B$. All these coordinates belong to $\mu_{U^2}$.

For $j\ge1$ the high arguments are trivial and all but the first low argument are one. As a Laurent polynomial in its first low argument, this specialization has rational coefficients and is nonzero at one. Its exponent width is at most $2\sqrt{BR_j}$ by Cauchy–Schwarz. The first low argument $\xi_1^{B^j}$ has order $B^{g+1-j}$ and hence degree at least $\varphi(B^2)$ over $\mathbb Q$. By (1) the specialization cannot vanish there. This works for **every** choice of the remaining characters.

In layer zero the high characters are fixed at $(\xi_1^U,1,\ldots,1)$. To find a suitable low coefficient define
$$
 m(s)=\min_{u+Ar=s}(u^2+r^2)=s^2/B+B\operatorname{dist}(As/B,\mathbb Z)^2.
$$
The last identity follows by completing the square. Since distance to the integers is 1-Lipschitz and at most $1/2$,
$$
 m(s+1)-m(s)\le(2s+1)/B+A.
$$
Take the least positive $s+1$ with $m(s+1)>R_0$. Then $m(s)\le R_0$, $s\le\sqrt{BR_0}$, and
$$
 0\le\Delta=R_0-m(s)<2\sqrt{R_0/B}+A+1/B<A^2/4 .
$$
No monotonicity of $m$ is required.

Take the coefficient of $X_1^s$ after fixing the high characters. It is nonzero as a Laurent polynomial in the remaining low arguments. Indeed write $\Delta$ as a sum of four integer squares. Use their roots as the next four low outputs and zero for the others. Each chosen root $t$ satisfies $|t|<A/2$, so $m(t)=t^2$ by the displayed distance formula. These prescribed outputs consume the full radius $R_0$ at their minimum. Every contributing vector must use those minima and zero high coordinates. The coefficient therefore equals a positive integer multiple of $c_{0,R_0}$, independently of the high characters.

Every remaining low exponent in that coefficient has absolute value at most $\sqrt{B\Delta}$, so its width is strictly below $B$. By Fourier inversion on $(\mathbb Z/B)^{h-1}$ the coefficient is nonzero at some choice of $\xi_2,\ldots,\xi_h\in\mu_B$. With this choice the first factor is a nonzero Laurent polynomial in $X_1$ over $\mathbb Q(\mu_B)$. Its width is at most $2\sqrt{BR_0}$. But
$$
 [\mathbb Q(\xi_1):\mathbb Q(\mu_B)]=\varphi(B^{g+1})/\varphi(B)=B^g\ge B^2 .
$$
Fixing $\xi_1^U$ did not leave the coefficient field. The first factor is therefore nonzero at $\xi_1$ too. This contradicts $G(\xi)=0$.

## Range of the argument

The same proof allows radices $B_j=A_j^2+1$ with $U=\prod_j B_j$, place values $u_j=\prod_{i<j}B_i$, and factors $F_j(X^{u_j},X^{Uu_j})$. Use $\xi_1$ of order $UB_0$ and the other coordinates of order dividing $B_0$. The needed degree comparisons are
$$
 2\sqrt{B_0R_0}<\varphi(UB_0)/\varphi(B_0),\qquad
 2\sqrt{B_jR_j}<\varphi(UB_0/u_j)\quad(j\ge1).
$$
Keep the second inequality of (1) for the first layer with $B_0,A_0$. These conditions hold for comparable radices $B_j=B_0^{1+o(1)}$ and $R_j\le B_j^{2+o(1)}$. Indeed $\varphi(UB_0)/\varphi(B_0)\ge\varphi(U)$ and $B_0B_j\mid UB_0/u_j$. Later layers may omit high axes, and a later factor need only have nonzero mass, rational coefficients and the indicated bound on its first low width. An extra final mask $L(X^U)$ with rational coefficients, nonzero mass and first-coordinate width below $\varphi(B_0)$ cannot kill this character either.

This obstruction is in characteristic zero. It concerns a product of layers and a uniform output on the entire residue group. It leaves open dependence between layers, a sum of several product representations, or weights needed only after a further summation.
