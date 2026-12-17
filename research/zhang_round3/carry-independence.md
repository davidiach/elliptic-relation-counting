# Why independent final digits cannot remove the carry

This argument concerns a proposed strengthening of [Zhang’s shared-shell identity, §6](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex). The strengthening asks that the low carry distribution be independent of the high labels. That condition would let one use the same shells to represent consecutive blocks of one long integer. We show an obstruction over characteristic zero. The normalization actually needed for consecutive blocks is weaker. The [direct-carry note](direct-carry.md) treats that question for a related product model.

## A radial layer

Let $A\ge 2$ be even, $B=A^2+1$ and $a\ge20$, $b\ge1$. For $v,w\in\mathbb Z^{a+b}$ let $x\in\mathbb Z^a$ and $y\in\mathbb Z^b$ be the first $a$ and last $b$ entries of $v+Aw$, respectively. Consider the Laurent polynomial
$$
 F(X,Z)=\sum_{v,w} c_{\|v\|^2+\|w\|^2} X^x Z^y
$$
where the coefficients have finite support and at least one is nonzero. The notation $X^x$ denotes the product of the corresponding coordinate powers. Put $R=\max\{j:c_j\ne0\}$.

**Lemma.** For every choice of nonzero complex numbers $Z_1,\ldots,Z_b$, the polynomial $F(X,Z)$ in $X$ is nonzero.

For an integer $s$ let $m(s)=\min_{u+Ar=s}(u^2+r^2)$. Completing the square gives
$$
 m(s)=s^2/B+B\operatorname{dist}(As/B,\mathbb Z)^2.
$$
Thus $m(Bt)=Bt^2$, and $m(s)=s^2$ when $|s|\le A/2$. In each case the minimizer is unique. Write $R=Bq+r$, $0\le r\le A^2$. Express $q$ as the sum of four integer squares by Lagrange’s four-square theorem. Choose the first four $x_i$ as $B$ times these four integers. Split $r$ into four nonnegative integers at most $A^2/4$, and express each as a sum of four squares. Take their sixteen roots as the next $x_i$, padding all further coordinates by zero. Then $\sum_i m(x_i)=R$. At this low vector the only contributing representation uses the unique minimizers and zero high coordinates. Its coefficient is $c_R$, proving the lemma.

## Products of layers

Let $X$ encode the actual low output and $Z$ encode the high output. Suppose their finite weighted generating function is a product of layers
$$
 G(X,Z)=\prod_j F_j(X^{u_j},Z^{v_j})\prod_i L_i(X),
$$
where $u_j,v_j$ are positive integer place values, each $F_j$ is as in the lemma with its own parameters, and the $L_i$ are arbitrary nonzero Laurent polynomials. Powers of a tuple act coordinatewise. We can also omit some axes from a factor, provided it still has twenty low axes whenever it uses high axes. In particular this model allows arbitrary independent low-only final digits and different radices. By the lemma and the integral-domain property, $G(X,\zeta)$ is nonzero as a Laurent polynomial for **every** tuple of roots of unity $\zeta$.

Fix a low modulus $U$ and a high modulus $V>1$. Given a low residue $r\in\{0,\ldots,U-1\}^a$, the low carry $h\in\mathbb Z^a$ specifies the exact low integer vector $r+Uh$. If the total weight for each fixed $r,h$ were independent of the high residue vector modulo $V$, any nontrivial high character would give
$$
 [X^{r+Uh}]G(X,\zeta)=0,\qquad \zeta\in\mu_V^b,\quad \zeta\ne(1,\ldots,1).
$$
As $r,h$ run through all possibilities this would force $G(X,\zeta)=0$, a contradiction. Thus independent end layers cannot repair that particular dependence. A purely high extra factor which itself kills the character falls outside the product hypothesis.

## A finite moment version

For a single layer fix a low residue $r$ modulo $B$ in centered representatives and write $x=r+Bh$. Since $\|x\|^2\le BR$, one has $\|h\|_1\le\sqrt{aR/B}+a/2$. On this finite set every function of $h$ is represented by a polynomial of total degree at most $\lfloor2\sqrt{aR/B}+a\rfloor$. Indeed index the integers in the order $0,1,-1,2,-2,\ldots$ by nonnegative integers. The index of $z$ is at most $2|z|$. For each tuple of indices of total at most the displayed degree take the product, in each coordinate, of the linear factors vanishing at all earlier nodes. Evaluation on the ordered tuples is triangular with nonzero diagonal, proving the interpolation assertion on a superset of the needed nodes. Since $h=(x-r)/B$, the same total degree suffices in $x$.

Consequently, making **all** low moments through this degree independent of the high labels at fixed low residue would imply the impossible independence of each exact low coefficient. It is unnecessary to ask that the same moments be equal for different low residues.

## Scope

For $a=b$ and $U=V$, exact normalization of the combined output $x+Uy$ modulo $U^2$ requires only $G(\xi,\xi^U)=0$ for the nontrivial $U^2$-torsion tuples, along with the correct total mass. Nonvanishing as a polynomial in free $X$ does not imply nonvanishing at those particular points. This result rules out a sufficient intermediate condition. It gives no lower bound for all possible digit representations.
