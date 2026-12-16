# Streaming the rational-weight version

The question here is whether the long polynomial arrays in Zhang's [16 December schedule](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex) are necessary at its leading time constant. The following is a written derivation from that algorithm and the earlier [field-valued streaming argument, §§1–5](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/residue-space.md).

**Claim under the cited algorithmic lemmas.** Let $n=3+\lceil\log_2 q\rceil$ up to an additive constant, $d\sim\sqrt{12n/\log_2 n}$ and $\log_2 Y=n/d+O(\sqrt n)$. The rational-weight groups admit the bounds

$$
 T\le 2^{O(\sqrt n)}(Y^{10}+Y^6 n^{d/2}),\qquad S\le 2^{O(\sqrt n)}
$$

on the single-tape model. This drops the $Y^2$ in the stated working-space bound of the December 16 schedule. It does not improve the time exponent or the leading constant. Earlier variants already have small-space arguments. The point here is compatibility with [clearing rational denominators](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex) when the denominator might vanish in the input field.

## One scalar before division

Fix a sum, branch and slope group. Write $D_w=p^eD'$ with $p\nmid D'$, $R=(\mathbb Z/p^{e+1})[x]/(\tilde f)$ for the free unramified lift and $k=R/pR$. Throughout this group, use one consistent lift per unit base and take its inverse as a series. Let $\widehat H$ be the shifted, denominator-cleared polynomial of degree less than $N$ in the December 16 argument. Write $H$ for the canonical lifted series. What matters is

$$
 \widehat H=D_w H\pmod{t^{K+1}}.
$$

Choose lifts $\tau(S)$ of $t(S)$ with **exactly zero** constant term and $W(S)$ of the branch multiplier, the same for every node. The linear map on polynomials

$$
 F(A)=[S^K](1+S+\cdots+S^K)W(S)A(\tau(S))
$$

kills $t^{K+1}R[t]$. Let $L_i$ be the Lagrange basis at $N$ nodes $\lambda_i$ with distinct nonzero residues. Their differences are units. In $R$ we have

$$
 \sum_i \widehat H(\lambda_i) F(L_i)=F(\widehat H)=D_w F(H).
$$

Consequently one may accumulate a **single ring element** over the nodes. Only at the end of the group divide its power-basis representatives by $p^e$, reduce modulo $p$ and multiply by $(D'\bmod p)^{-1}$. A change of representative changes the integer quotient by a multiple of $p$. No division is made on an individual node or on any summand of that node.

Sum the reduced scalars over groups belonging to the same cleared sum. The degree bound on the resulting polynomial gives its value at one by summing coefficients through $K$. Divide by the common curve clearing factor at one, then combine the different sums. Individual groups need no degree bound in $S$ after composition. Groups with different $D_w$ are reduced separately.

## Why the weights and base values can also be streamed

Use $O_*(\cdot)$ to allow $2^{O(\sqrt n)}$ factors, including operations on short ring elements. Here $K,N=O_*(Y^2)$. The near-identity computations in §§1–5 of the field argument work over $R$ with the following choices.

1. Choose nodal parameters as there, excluding $\pm1$ for every single parameter and pair product with either sign. Lift the parameters as units and use their actual inverses. Form initial nodal coordinates by the rational parametrization in the ring, ensuring exact nodal identities. Lift the endpoint data arbitrarily. In defining the two-point abscissa polynomial use the symmetric product from §2.1 over the lifted coefficients. Its two roots at zero are the corresponding nodal abscissas exactly. The elementary nodal addition identity holds over the ring by clearing the unit denominators in the integral rational identity. The symmetric product has scalar coefficients because sign changes permute the two abscissas and each pair of ordinate branches has unit difference.
2. Use the same equation $F_0(S,t)=\Delta_E(S)c_{4,T}(t)^3-\Delta_T(t)c_{4,E}(S)^3$. Both partials at the origin are units. The constant term is exactly zero. Use the row of the coordinate table in §2.2 selected by the **residue** characteristic, lifting its formulas literally. We only need the row to describe the desired coordinates modulo $p$. At the origin the scale and translation are exactly one and zero. Thus the cleared single- or two-point equation $G(S,t,w+V)$ has zero constant term and unit $V$ derivative at zero. Use its unique series root to define the lift of the relevant base. In particular a pair theta base can be lifted independently of the two single bases. Its repeated occurrences must use that same lift. We never need a Tate isomorphism over the lifted ring. After reduction, the prescribed unit bases are recovered by uniqueness of the simple roots.
3. For an implicit equation $f(X)$ with simple root at the origin and $c=f_X(0)$ a unit, use the polynomial kernel
   $$
   \mathcal R_m(f,X)=(f_X/c)\sum_{j=0}^m X^{m-j}(X-f/c)^j .
   $$
   The substitution proof of §3.1 applies verbatim at the algebraic level. Indeed $f=(X-a)C$ for the chosen series root $a$ and a unit $C$. The term $C'/C$ has no residue. Giving parameters weight two and $X$ weight one, $X-f/c$ has weight at least two. The omitted terms cannot contribute through parameter degree $m/2$ in the requested coefficient. Use $m=6K$ for $V$ and $2K$ for $S$. At scalar nodes use binary geometric-sum recurrences, so no difference between two arbitrary ring elements is inverted.
4. To expand $(1+z)^{a/b}$ through order $m$ with $p\nmid b$, update $\binom{a/b}{i}$ by its consecutive ratio, stripping powers of $p$ before unit inversions. Store the exact valuation and the unit part modulo $p^{e+1}$, even while the coefficient vanishes at the working precision. The valuations are nonnegative since each $p^j$ divides at least $\lfloor i/p^j\rfloor$ of the first $i$ numerator factors in the arithmetic progression. Stop at an exact zero numerator. These series obey the power identities by reduction of the identities over the $p$-integral rationals. This handles signed integer powers and, for odd $p$, the quarter powers used for the scale. In characteristic two use the lifted $a_1(S)$ for the scale. Opposite powers represent reciprocal series through the truncation order. They are evaluated separately at a scalar node.
5. For the geometric interpolation grids of §1.1, find a ratio of sufficiently large order in the **residue field** and lift it. All nontrivial differences used to form weights have unit reduction. If an evaluation point coincides with a grid point only modulo $p$, use the product definition or synthetic division for that single collision. In particular no accelerated ratio formula may divide by a nonunit. For the cost bound below even computing the complete truncated projection weight afresh at each $t$ node in $O_*(K)$ operations suffices. To see this, for $H(z)=\prod_{j=0}^{D}(1-\rho^{-j}z)$ generate $h_i=[z^i]H$ by
   $$
   h_0=1,\qquad h_i=-\rho^{1-i}\frac{1-\rho^{-(D+2-i)}}{1-\rho^{-i}}h_{i-1}.
   $$
   This follows by shifting $z$ by the geometric ratio in the product. For the omitted root $\rho^j$, update the coefficient of $H/(1-\rho^{-j}z)$ by adding $\rho^{-j}$ times the preceding output coefficient to $h_i$. Stop at $i=K$. Normalize with $\prod_{i\ne j}(1-\rho^{j-i})$, maintained across consecutive $j$ by multiplying by $(1-\rho^{j+1})/(1-\rho^{j-D})$. Increasing the order bound by two keeps all denominators units. The fixed high coefficient on the $S$ axis requires linear total work over that axis as in §1.1.
   In detail, write $H_k$ for the truncation of $H$ to degree $k$. The product shift and the omitted boundary term give
   $$
   (1-z)H_k(\rho^{-1}z)=(1-\rho^{-D-1}z)H_k(z)
                +(\rho^{-D-1}-\rho^{-k})h_k z^{k+1}.
   $$
   At $z=\rho^j$ solve for $H_k(z)$ from the previous value, starting at $j=0$ where the left side vanishes. The divisor is a unit. The desired weight is $\rho^{-jk}H_k(\rho^j)/d_j$ where $d_j$ denotes the normalization product above. For a scaled grid apply the inverse scaling to the coefficient functional.

## Accounting

A single base value at a node needs $O_*(K^4)$ bit operations. Here are the dimension and truncation checks behind that bound.

* Use the two-point equation so a pair base needs only one implicit $V$ axis besides $S$. The two kernels and the truncated binomials use $O(K)$ factors of bounded $S$ degree and $t$ degree $O(K)$. For any fixed nonnegative $t$ degree $i$, the Laurent exponents in the multiplicative variable of the primitive Tate terms are $O(i+1)$. Clear their fixed $(1-U)$ denominators as in the field construction. Across a product the $t$ coefficients through order $K$ therefore have Laurent exponents $O(K)$. Multiply by a sufficient $U^a$ with $a=O(K)$ and compensate by the Taylor series for $(w+V)^{-a}$ through order $6K$. First project to low $t$ degree, then interpolate in $V,S$. This avoids aliasing from high $t$ coefficients. Use $O_*(K^2)$ points on the $t$ axis and $O_*(K)$ on each other axis. Exclude residues $w+V=0,1$ on the $V$ axis by taking a sufficiently long consecutive segment of the geometric grid.
* Loop over $t,V,S$ with $S$ innermost. At a fixed $t,V$, the primitive sums with $ij\le K$, the power expansions and Taylor corrections need $O_*(K)$ work. The projection in $t$ needs its weights only through order $K$. With $U$ present the powered base is independent of $S$ before applying the kernels. The full sweep over $S$ costs $O_*(K)$ by the fixed-coefficient recurrence and repeated squaring. The scale case can omit $V$ and spend $O_*(K)$ at each $S$. This gives the stated $O_*(K^4)$ per base. Selecting grid ratios by the residue-field scan in §1.1 stays within this budget.
* For $F(L_i)$ use the ordinate factor computation in §4.1. The derivative at the chosen initial root is a unit. Expanding the reciprocal in powers of the difference from the nodal equation uses $K+1$ terms. Its remaining negative power has a unit constant and is handled as above. This produces a representative of $W$ of $S$ degree $O_*(K)$, at cost $O_*(K^2)$ per $S$ point. For composition use $\mathcal R_{2K}(F_0,t)$ and extract $[S^K t^{2K}]$ after multiplying by this representative, $1+S+\cdots+S^K$ and $L_i(t)$. The degrees in $S,t$ are at most $O_*(K),O_*(K^2)$ respectively. Compute $L_i(t)$ by a product with its fixed normalization, allowing $O_*(K)$ work per grid point. This gives $O_*(K^4)$ per output weight.
* There are $O_*(Y^2)$ node calls altogether. The cost of the new outer computation is $O_*(Y^{10})$. The local sum of positive powers, including nonzero nonunit bases, is unchanged. Its total cost is $O_*(Y^6 n^{d/2})$. Live counters, scalar buffers, weights, short tables and a single local workspace occupy $O_*(1)$ bits. A full single-tape scan per short-record operation is absorbed by that factor. When the residue field is too small to supply a grid, the original finite-size fallback applies because $\log K=o(n)$.

The algebraic check in [check_streaming.py](check_streaming.py) compares scalar accumulation to dense coefficient recovery, including bad individual node values. It also checks geometric interpolation over rings with zero divisors. No end-to-end implementation or new formal time theorem is claimed.
