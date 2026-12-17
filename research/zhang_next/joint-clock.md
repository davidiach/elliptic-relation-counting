# A smaller deterministic time constant in polynomial space

**Research note, 16 December 2026.** The proof below modifies Zhang's polynomial-space algorithm. It relies on the written results cited below, including his positive definite Gaussian summation lemma. The end-to-end complexity bound is a mathematical argument and has not been verified by a proof assistant.

## Result and comparison

Let $q$ be a prime power, $n=3+\lceil\log_2 q\rceil$ and $X=\sqrt{n\log_2 n}$. Use the explicit field, nonsingular long Weierstrass equation, arbitrary rational points and deterministic multitape bit model of [Zhang’s supplementary paper](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/intro.tex). Under the same hypotheses as [Appendix G](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/poly.tex), one can return the least nonnegative solution of $[i]P=Q$, or report that none exists, with
$$
 \log_2 T\le (3\sqrt{21}+o(1))X,\qquad S_{\rm work}=n^{O(1)} .                \tag{1}
$$
This includes the order calculation and works in all characteristics. The existing bound in that space class is $\sqrt{24}+\sqrt{80}$. Since $(3\sqrt{21})^2=189$ and $(\sqrt{24}+\sqrt{80})^2=104+2\sqrt{1920}>189$ by $4\cdot1920>85^2$, the leading coefficient decreases strictly. The comparison is between upper bounds. It gives no finite-size speed estimate. The separate unrestricted-space time coefficient $\sqrt{12}$ remains much smaller.

## 1. What changes

In [Zhang’s digit comparison, §8.4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/blocks.md), splitting the geometric index $k$ in two still leaves the term $b\ell$ in the Laurent exponent $b\ell+k$. After absorbing the fixed $b$, one still pays for products $x_i\ell$. Instead, *first* take the Laurent exponent itself as a coordinate, then split it with the radix matched to its actual range. The use of $w$ in a different, redundant-digit construction already appears in [Zhang’s residue note, (9)](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/residue-shell.md). Here a unique two-part representation works directly in polynomial space because the **entire energy** is handled by a separate Fourier weight, as in [the window algorithm, §§5.3–6](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/stream-window.md). Bounding $k$ and $\ell$ separately would lose the gain.

Use the notation of Appendix G. Set $c=\sqrt{21}$ and $u=3$, and choose
$$
 a=\left\lceil c\sqrt{n/\lceil\log_2 n\rceil}\right\rceil,\quad
 d=\lceil a/u\rceil,\qquad B=2^{\lceil n/a\rceil}.
$$
Write $V\lesssim W$ for $V\le W B^{o(1)}$. We have $\log_2 B\sim X/c$. Retain the scalar ball, carry separation, digit witnesses, cyclotomic construction, choice of columns and finite cone of Appendix G. We use its following bounds.

* There are $B^{o(1)}$ outer choices, with $a$ scalar variables or fewer and $|x_i|\lesssim B$. There are at most $d+o(a)$ variable quotients and $o(a)$ ordinary or squared theta indices per summand. The common multiplier bound is $Y=B^{u+o(1)}$.
* A sufficiently large cutoff $K=B^{2+2u+o(1)}$ covers every needed coefficient. Every retained nonzero cone term with $0\le E\le K$ satisfies $|w|\le3b\sqrt K$, $|\nu|,|\ell|\le6\sqrt K$ for its multiplier $1\le b\le Y$. An ordinary or duplicated theta index $j$ has $|j|=O(1+\sqrt K)$.
* The individual quotient energy and Laurent exponent are
$$
 e_b=T_\ell+T_{\nu+1}+\nu k,\quad T_y=y(y-1)/2,\qquad w=b\ell+k .
$$
The finite-cone sign is $1_{q_b<0}-1_{k<0}$, $q_b=w-b^2\nu-b/2$. Its slope pieces each separate into a signed sum of two half-planes. Use the same slope list throughout. The only variable quotient powers involving the scalar digits and an angle arise from $Z_v^w$ with $Z_v=\prod_i U_i^{v_i(x)}$, $v_i$ integral affine. This last assertion can be read directly from the [Tate quotient formula](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/tate.tex) together with the cone expansion. The sign $(-1)^{\ell+\nu}$ stays separate.

## 2. A unique representation with smaller exponents

Take $R=\lceil\sqrt{3Y\lceil\sqrt K\rceil+1}\rceil$. For each quotient replace the integers $(\ell,\nu,k)$ by
$$
 (\ell,\nu,h,r),\qquad 0\le r<R,\qquad w=Rh+r,\qquad k=Rh+r-b\ell.             \tag{2}
$$
Euclidean division, including at negative $w$, makes (2) a bijection. Only the remainder needs an interval. Holding the scalar, $\ell$ and $\nu$ variables fixed, the Lean theorem `sum_all_axes` reindexes an arbitrary finite sum simultaneously over all geometric coordinates with shifts $b\ell$. It allows a coupled support and an arbitrary weight in an additive commutative monoid. Keep the two unbounded original variables $\ell,\nu$ unchanged. Both half-planes of each slope difference remain affine after substitution. Parity and integrality are preserved. For ordinary factors, write $j=Rh+r$ with a separate pair and the same remainder rule. In a squared factor the actual exponent is $2j+\epsilon$ by [the duplication identity](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/refinement.tex). Its constant multiplicative factor is handled as before, including the vanished branch in characteristic two.

On the required support both digits have size $O(R)$, with $R=B^{u+1/2+o(1)}$. Indeed $|w|\le R^2$ and $|j|=O(R^2)$. This saves half a power of $B$ on the largest remaining angle digit compared with a direct radix-$Y$ split of $k$ at this same $u$. The original $\ell$ still occurs in $E$, the sign, and the cone conditions. **It no longer occurs in $Z_v^w$.** Each factor $U_i^{(Rh+r)v_i(x)}$ is treated as two products of powers. In the first product absorb $R$ into the fixed unit exponents before truncation. Absorb the fixed coefficients of $v_i(x)$ in both. The remaining monomials are $h,r,hx_i,rx_i$. Ordinary positions give the same list with possible scalar-only terms. As in Appendix G, the scalar quadratics use $1,x_i,\binom{x_i}{2},x_i x_j$. Signs and the power $t^E$ are excluded from this accounting.

After the strictly positive shift and compensating truncated inverse, the sum of all exponents of unit representatives has a computable bound
$$
 J\lesssim B^2+BR\lesssim B^{u+3/2}=B^{9/2}.                             \tag{3}
$$
For example choose the shifts one larger than the integer bounds on the respective absolute monomials and add the bounds on both shifted powers. There are polynomially many bases. Large fixed signed coefficients have polynomial bit length and are covered by the [arbitrary fixed power evaluation lemma](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/space.tex). No negative power of a potentially vanishing evaluated unit is needed. The shifts are taken on the effective signed support before separating either half-plane. The two sides use identical extensions off support, so cancellation survives the substitution.

## 3. Keeping the energy separate

The original-field polynomial now has degree at most $K+KJ$ up to harmless scalar factors. Interpolate at $O(K(J+1))$ distinct nonzero geometric nodes as in Zhang. At one node $\lambda$ multiply each term by the **single** integer polynomial representative $A_E$ of $\lambda^E$ in the original power basis. It has degree less than the field degree $f$ and coefficient norm at most $fp$ for field characteristic $p$. Only the other bases are raised to their shifted exponents in the auxiliary lift. Consequently a node sum has degree at most $(f-1)(J+1)$ and norm at most $2^{O(n)}(fp)^{J+1}$. The term count bound follows from $O(a)$ bounded coordinates, each of $O(X)$ bits, with $aX=O(n)$.

The [short multiplier reconstruction](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/paper/direct.tex) thus needs $\lesssim J$ auxiliary primes each of size $\lesssim J$. At a good root reduce $A_e$ there for each $0\le e\le K$ and denote the nonnegative representative by $a_e$. A zero is allowed for this weight. Only the unit bases require logarithm tables. Keep the finite weight $a_E1_{0\le E\le K}$ as a separate degree-frequency transform. In particular there is no exponent of size $K$ charged to (3). The actual energy $E$ remains integer-valued quadratic after (2). The same polynomial is used even where a single half-plane produces negative energies, with the finite weight extended by zero before periodization.

## 4. Gaussian control after the substitution

Let $U_{\rm old}$ be the positive quadratic control in Appendix G, equation labeled `eq:windowU`, with the original dimension used in its normalization. Write $z$ for the new lattice vector and $Fz$ for the old vector specified by (2) and the ordinary substitutions. With $m$ the number of new remainders set
$$
 U'(z)=\frac12 U_{\rm old}(Fz)+\frac{1}{2(m+1)}\sum_i(r_i/R)^2.
$$
This is at most one on the required support. The map $z\mapsto(Fz,(r_i)_i)$ is invertible over the reals. For a quotient the inverse recovers $h=(k+b\ell-r)/R$, and for an ordinary factor $h=(j-r)/R$. The map and inverse have norms at most $2^{O(X)}$. Thus the new quadratic part is positive definite with both its norm and its inverse norm at most $2^{O(X)}$. The bound $U_{\rm old}(Fz)\le 2U'(z)$ gives the same bounds on $\|x\|^2$ and $|E|$ throughout each sublevel set up to constants. The Gaussian mass bound remains $2^{O(n)}$ by completing the square or direct domination. These are bounds on the full lattice, including the added free coordinates.

Apply the flat-top replacement in Appendix G to $U'$ with the extra factor $\ell_{\rm aux}$ in the magnitude bound for the weight $a_E$ at auxiliary prime $\ell_{\rm aux}$. This adds $O(\log \ell_{\rm aux})$ to an $O(n)$ bit precision. On the enlarged $U'=O(n)$ region choose the scalar-ball period $T_x\lesssim B^2$ and energy period $T_E\lesssim K$ above twice the respective magnitude and cutoff bounds. Both periods exist by the preceding estimates and Zhang's slope ratio $B^{o(1)}$. There is no aliasing inside the region. Outside, the two periodic selectors have absolute values at most one and $\ell_{\rm aux}$ respectively. The same tail estimate applies by increasing the flat-top and tail parameters by a constant factor. The remainder intervals are exact, and the affine half-planes can be cut to intervals covering this enlarged region. All coefficients and endpoints have bit length $O(X)$ for the interval part, after clearing denominators. All rational data have polynomial bit length. Fourier inversion of the carry condition costs $B^{o(1)}$.

After expanding the flat-top function and separating the half-planes, each sum uses
$$
 D\le a+4d+o(a),\qquad s\le 2d+o(a)
$$
integer variables and affine intervals respectively. The additional ordinary digits and intervals number $o(a)$. Each sign combination, shift, slope and frequency weight can be streamed. The total log of the absolute weight bound is $O(n)$ as in [the window algorithm, §6](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/stream-window.md), so its rounding argument still applies. By the positive definite interval lemma in Appendix G the cost per sum is at most $n^{(a+6d)/2+o(a)}$ with polynomial workspace.

## 5. The full clock

There are $\lesssim KJ$ original nodes, $\lesssim J$ primes per node and $\lesssim J$ power frequencies per prime. The two further periods multiply to at most $KB^{2+o(1)}$. The analytic cost is therefore bounded by
$$
 (KJ)J^2(KB^2)B^{o(1)} n^{(a+6d)/2+o(a)}
   = B^{63/2+o(1)} n^{(a+6d)/2+o(a)}.                                  \tag{4}
$$
Here $K=B^{8+o(1)}$ and $J$ can be padded to $B^{9/2+o(1)}$. The remaining work is as follows, in each row up to factors $B^{o(1)}$.

| Operation across all nodes | Cost bound | Power of $B$ |
|---|---:|---:|
| Find the common geometric ratio | $K^6$ | $48$ |
| Fixed powers and transposed interpolation weights | $K^6J$ | $52.5$ |
| Short multipliers, rescans and field tables | $(KJ)J^3$ | $26$ |
| Recompute power transform inside energy loop | $K^2J^4$ | $34$ |
| Stream all energy coefficients from the original field | $K^3J^2$ | $33$ |

For the second row, the $K^5$ per-node estimate from the space appendix is important. For the last two rows the schedule is exactly [Zhang’s §7](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/stream-window.md). Iterate the energy frequencies outside the power frequencies, forming one energy coefficient by successively generating the $K+1$ original-field powers. Hold the resulting coefficient through the inner loops. No array of length $K$ is retained. The bound $K^7=B^{56+o(1)}$ covers these costs and the unchanged preprocessing.

Finally $a\log_2 n\sim c X$ and $d/a\to 1/3$. The coefficient in (4) is
$$
 \frac{63}{2c}+\frac{3c}{2}=3\sqrt{21},\qquad
 \frac{56}{c}<3\sqrt{21}.
$$
All added registers are for polynomial-bit quantities. This proves (1) using the stated input lemmas. The result lies outside the separate-coordinate comparison of §8.4 because (2) changes the two coordinates jointly before allocating digits.

[JointClock.lean](JointClock.lean) and [check_joint.py](check_joint.py) provide local algebra and finite checks. No end-to-end implementation, machine-checked proof of (1), or claim about the unrestricted record is intended.
