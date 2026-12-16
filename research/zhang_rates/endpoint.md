# How much changes if we only ask for the final scalar?

[The series obstruction](branch.md) uses a projection throughout the deformation. A faster solver might instead recover just the number at $S=1$. Here are three results for this proposal. Each one has its own input model. None gives a lower bound for the discrete logarithm problem.

## A finite-field result with polynomial coefficients

Fix the columns as in the series note and let the unknown expression be a squarefree polynomial
$$
 F=\sum_{I\subseteq [s]} f_I(S)Y_I,\qquad \deg f_I\le K .
$$
A query selects a branch and returns its entire expansion through order $K$. The output is $F(1,y)$. Even a deterministic adaptive algorithm for this problem needs at least $2^{s-e}$ probes on the zero input, where $K\ge 2s$ and $e\le7$ counts the exceptional columns. This holds in every characteristic.

Indeed take an unqueried surviving idempotent $e_b$ of the truncated branch algebra and write $v$ for the lowest nonzero coefficient index of its projection. Form $S^{K-v}e_b$ in that algebra. **Now choose the degree-at-most-$K$ representative separately for every squarefree coefficient.** This is a legitimate input polynomial. All queried expansions are zero. The projected polynomial is exactly a nonzero constant times $S^K$, by linearity and the degree bounds on its coefficients. Its output at one is nonzero. Thus truncating to form this adversarial input has not lost the output information we need.

The full coefficient range is essential to this construction. Specific net products can have considerably less freedom after clearing their denominators.

## A result for constant combinations of two nets

Work in odd characteristic. Use the $2^s$ products $V_J$ and $W_{2e_a}V_J$ from the repeated-anchor proof in the series note. A probe gives one branch of an unknown linear combination of these products, through degree $K$. The output is its value at the chosen endpoint. One may multiply all products by the same clearing factor that is a unit at both ends.

**Finite fields, shared probes.** If the same probes must support every choice of input ordinate signs at fixed abscissas, their number $t$ satisfies
$$
               t(K+1)\ge2^s.
$$
This remains true for a common adaptive probe phase before the endpoint signs are revealed. The matrix of values of the products over all endpoint signs is invertible. This follows by the same triangular argument as at zero, now at the endpoint, using distinct input abscissas and nonzero ordinate differences. Thus the endpoints together determine every coefficient of the unknown combination. On the zero path, fewer than $2^s$ scalar measurements have a nontrivial kernel, contradicting recovery for some endpoint. For $r$ possible lists on the zero paths as the signs vary one similarly has $rt(K+1)\ge2^s$, by taking their union.

**Generic abscissas, even a single chosen endpoint.** Let $k_0$ be a field of odd characteristic with enough distinct nodal parameters. Fix those parameters and a smooth elliptic curve over $k_0$. Let $B=k_0(x_1,\dots,x_s)$ with the endpoint abscissas independent indeterminates. Let $k$ be obtained by adjoining the ordinates $y_i$. For unknown combinations with coefficients in $k$, the same inequality $t(K+1)\ge2^s$ holds for a single prescribed endpoint, even when the algorithm knows it and selects probes adaptively.

To prove this, write $Z_i=2y_i+a_1x_i+a_3$. Then $Z_i^2$ is the separable cubic $4N(x_i)+(a_1x_i+a_3)^2$ of the completed-square curve. Its square class in $B$ is independent of the others. Take the valuation at an irreducible factor involving $x_i$ alone. The valuation is one there and zero on every other cubic. Hence this is a multiquadratic extension of degree $2^s$, with all independent sign changes as automorphisms. The endpoint values of the products are linearly independent over $B$. Any dependence would remain valid at every conjugate endpoint, contradicting the invertible evaluation matrix just proved.

By contrast each coefficient of every **nodal** branch of a test product belongs to $B$. The point at zero is rational over $k_0$ and all subsequent coefficients follow from the simple-root equations over $B$. If $t(K+1)<2^s$, solve the homogeneous equations for vanishing on the queried branches over $B$. A nonzero solution exists. Its value at the prescribed endpoint cannot vanish by the independence just established. It is indistinguishable from zero on the zero path.

The generic result requires the nodal parameters to be defined over the base before adjoining the endpoint ordinates. It does not specialize automatically to a finite field, where the independent square classes are unavailable. The shared-probe result over finite fields instead restricts how the probe list can depend on the target signs.

## Implication for the proposed scale

For $U=n^{1/3}(\log_2 n)^{2/3}$, $s=\Omega(n/U)$, and $K=2^{O(U)}$, even the loss of $K+1$ in the denominator leaves $t=2^{\Omega(n/U)}$ in the two-net models above. A finite-field method that tailors the query set to the input ordinates and exploits the particular coefficients of the discrete-log search remains outside these bounds. This is the specific distinction between a general-purpose interpolation improvement and a new identity for the search sum.
