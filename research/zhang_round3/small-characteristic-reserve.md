# Completing a short table in small characteristic

**Conditional research result.** The reduction below improves the exceptional-set estimate in Zhang's December 15 supplement. It assumes the underlying counting, lifting, and specialization results identified below. This is a paper argument. It does not prove a new time exponent or cover every curve.

Write $q=p^m$, $n=3+\lceil\log_2 q\rceil$, $s=\lceil\sqrt n\rceil$, $X=\sqrt{n\log_2 n}$, and $D_*=2^{O(\sqrt n)}$. Constants may depend on fixed range parameters. Use the same explicit field model as the supplement.

**Claim.** Fix any constant $C>0$. For $p\ge5$, suppose at least one of the following holds.

- $2^{v_2(m)}\log_2p=O(\sqrt X)$.
- $3^{v_3(m)}\log_2p=O(s)$.
- $\log_2p=O(s)$ and either $q\equiv1\pmod3$ or the curve has nonzero rational two-torsion.

In each field, among the indicated isomorphism classes over that field, at most
$$
                  O_C(q\,2^{-CX})
$$
can fail a deterministic test. On a passing curve, for every pair of rational points $P,Q$, the test and the least nonnegative scalar problem together cost at most $2^{(\sqrt6+o(1))X}$ bit operations and $2^{O_C(\sqrt n)}$ working bits, subject to the source results. Nonmembership is allowed. The ranges together include every curve when $\log_2p=O(\sqrt X)$, by separating odd and even $m$. The earlier estimate was $O(q\,2^{-40\sqrt n})$. This comparison concerns the upper bounds on exceptions. It gives no lower bound for either actual failure set.

**Corollary for all small characteristics.** If the all-curve result in `exterior-labels.md` is also assumed, the same exceptional-set estimate and costs hold for every $p\ge5$ with $\log_2 p=O(s)$, without a restriction on $m$ or on two-torsion. When $3^{v_3(m)}\log_2p\le s$ use the second range. Otherwise take the smallest $j\ge0$ such that $3^j\log_2p\ge s$. Then $j\le v_3(m)$, and $a=3^j$ divides $m$. The subfield of cardinality $k_0=p^a$ has $\log_2 k_0=\Theta(s)$, because either $j=0$ or $3^j\log_2p<3s$. Thus $h=m/a=O(s)$ and the source's $s+h+\lceil\log_2 k_0\rceil$ is $O(s)$. That theorem has no exceptional classes in this case.

## 1. Source assumptions and the change

The source is [Zhang's December 15 supplement at revision 50ed677](https://github.com/kzoacn/math/tree/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research). The source filenames in the following table and the corollary refer to that directory.

| Source | Input used |
|---|---|
| `ulmer-specialization.md` §§1–4 | Ordered sections, independence and specialization heights for the first range |
| `affine-cubic.md` §§1–6 | Ordered sections, the two branch values and inertia, independence, heights and simultaneous lifts for the other ranges |
| `hermitian-lifting.md` §§1–3 and `ulmer-oracle.md` §§1–7 | Common parameter, finite free algebra, and modular counts including the five interpolation axes |
| `relation-oracle.md` §§1–5 | Short-relation witnesses and complete recovery from a full table |
| `joint-windows.md` | Joint evaluation bound used in the count |

Use
$$
 B=2^{\lceil n/s\rceil},\qquad R=\sqrt{s}\,B/2^{100},\qquad
 t=\lceil (C+4)\sqrt{\log_2 n}\rceil .
$$
Rounding can use an integer upper bound for $C$. Assume $n$ sufficiently large that $s>t$. Finite initial sizes can be handled directly.

Keep **only the first $s-t$ columns** of the source's ordered table. Test whether the kernel of their integer combination map has a nonzero vector of Euclidean length at most $R$. If so, report test failure. The coverage search in §5 can also fail. Those are the only failures. The source allows any fixed positive constant in the denominator exponent of $R$. We use 100 throughout, including in the affine case, because the loss in dimension will dominate all fixed $O(s)$ terms.

A passing table of this length alone need not have small index in the point group. The next step uses any short dependence encountered while adding columns as a **positive multiple** of a radix place. This removes the need to prove that every added column is independent.

## 2. Completion or a redundant expansion

Denote the current map by $A:\mathbb Z^h\to E(\mathbb F_q)$. Start with $h=s-t$. Keep the invariant that no nonzero vector of length at most $R$ lies in its kernel. For each $0\le j<s$, try to append $D_j=[B^j]P$.

- If the enlarged table preserves the invariant, keep the point. Record $a_j=1$ and let $v_j$ be the new unit vector.
- Otherwise obtain a witness $(z,b)$ with $A(z)+[b]D_j=O$ and $0<\|(z,b)\|\le R$, by the source's minimum-layer search. The invariant forces $b\ne0$. Record $a_j=|b|$ and $v_j=-\operatorname{sgn}(b)z$, and leave the table unchanged.

Extend earlier vectors by zeros at each successful append. These records are equations in the original group. A rejected point is discarded after its witness is recorded. Later queries need neither that point nor its auxiliary lifts. Whenever the table reaches $s$ columns, the full recovery theorem in `relation-oracle.md` applies immediately. At most $t$ independently lifted points have been added, including the point under test.

In the other case all places have records in the final table. They satisfy
$$
          1\le a_j\le R,\qquad \|v_j\|\le R,\qquad
          A(v_j)=[a_j B^j]P .
$$
There is no division by $a_j$ in the group. In particular these integers can share factors with the point order.

Define the integer linear form and the group map on $x=(u,x_0,\ldots,x_{s-1})$ by
$$
 F(x)=u+\sum_{j=0}^{s-1}a_j B^j x_j,\qquad
 H(x)=[u]P+A\left(\sum_j v_j x_j\right)=[F(x)]P .
$$
Every $0\le i<2^n$ occurs as $F(x)$ with
$$
              \|x\|^2\le J_*=(s+1)(B\lceil R\rceil)^2 .
$$
Indeed, start with residual $i<B^s$. In descending order take the quotient and remainder by $a_j B^j$. At step $s-1$ the quotient is less than $B$. Each subsequent quotient is less than $B a_{j+1}/a_j\le B R$, even if the weights are out of numerical order. Use the final residual, less than $a_0$, as $u$. This explains why one free copy of $P$ is included even if $D_0$ failed its test.

For any integer interval $I\subseteq[0,2^n)$, existence of a scalar solution inside $I$ is now exactly existence of
$$
              \|x\|^2\le J_*,\qquad F(x)\in I,\qquad H(x)=Q .
$$
Signed vectors may be used. The forward implication uses the nonnegative construction and the reverse implication uses the identity for $H$. Hasse's bound puts the least solution in this range whenever it exists. Binary search on prefixes thus suffices.

To decide existence with counts modulo $p$, use the first occupied squared-norm layer. If two minimizers are equal modulo $2\ker H$, their midpoint is another integer solution inside the interval with smaller squared norm. Hence that layer has at most $2^{s+1}$ elements, since $\ker H$ has full rank. Set $U=\lceil\sqrt{J_*}\rceil$. Choose a prime $L>2U+2^{2(s+1)}(s+1)+2$ within twice this bound. For two distinct vectors the difference of the corresponding coordinate polynomials modulo $L$ is nonzero and has degree at most $s$. Some $\theta\bmod L$ therefore separates that entire layer by the values of $u+\sum_j\theta^{j+1}x_j\bmod L$. Scan layers, $\theta$, and residues. A singleton counts as one in every characteristic. Empty queries produce no nonzero count. This uses only $D_*$ calls. The interval plus the single congruence is within the source interface.

## 3. Accounting for the additional points

Here are details of the extension to the source's modular counting argument. The number of Frobenius blocks is $d\sim\sqrt6\sqrt{n/\log_2 n}$. Besides the original sections, every invocation above uses at most $t+O(1)$ arbitrary rational points. These include the temporary trial column, the possible free copy of $P$, and any target or anchor. Thus
$$
         2^{d(t+O(1))}=2^{O_C(s)} .
$$
This estimate concerns the **product** over all blocks.

Each invocation may rebuild the lifts. If $C_i$ is used with coefficient $f_i(x)$ and the target is $T$, write the shifted columns as $C_i+[b_i]P_*$ and the shifted target as $T+[b_0]P_*$. The separate anchor coefficient is $b_0-\sum_i b_i f_i(x)$, since the shifted target enters with coefficient $-1$. The shifts agree across the conjugate input branches. Only those selected branches must give the original point sum. The other branches are used to reconstruct the selected value by the projection in `ulmer-oracle.md` §5.

Use the first original point as the anchor $P_*$. Before testing the initial table, check its first $L_*$ positive multiples, with $L_*=2^{o(s)}$ sufficiently large as detailed below. Early vanishing itself certifies a short relation since $L_*<R$. In each block use the source's independently interpolated anchor. Translate each arbitrary point by a small multiple of $P_*$ at the input, compensating the anchor coefficient in the integer index. One can choose these shifts to make the arbitrary points nonidentity, non-two-torsion and pairwise distinct up to sign, also avoiding $\pm P_*$. At each step each forbidden point excludes at most one shift in the trial range. At the nodal end give each of these columns a separate smooth affine non-two-torsion initial value, distinct up to sign. Interpolate the abscissas and adjoin one monic quadratic ordinate equation per extra column as for the last column of `ulmer-oracle.md` §3. The two signs have identical abscissas. Both endpoint fibers are simple.

The original sections may specialize differently on other branches. At the input translate them by distinct $h_j\ge2$ times the independently lifted anchor, compensating the index there too. Avoid all previous abscissas, the identity and two-torsion on every local branch as in the source. In the affine case each block has one original determination. In the Legendre case each block depends on one common root of degree $D$ with $\log_2D=O(\sqrt X)=o(s)$. Write $D=1$ in the affine case. Even counting all extra signs separately, a bound of $1000d(s+t+10)^2 D\,2^{t+5}$ on the trial range suffices for all sufficiently large $n$. One can take this as $L_*$. At the nodal end choose the independent anchor value last. In multiplicative coordinates a forbidden equality reduces to $a^e=c$ with $0<|e|\le2L_*+2$, since the shifts are distinct and larger than one. There are $D_*$ forbidden values in total. The field size exceeds that bound for large $n$.

All added roots together increase the rank of the source's finite free algebra by at most $2^{d(t+O(1))}$. The source's primitive-element construction and bounded-height representations in `ulmer-oracle.md` §§4–5 depend polynomially on this rank and on the heights of the column formulas. They allow products of fields. No irreducibility of the extra quadratic equations is required. The extra choices do not create an interpolation axis per column. Each individual base used for a power depends on at most two point coordinates, together with the common algebra generator, the local Tate parameter and the main parameter. The five-axis recomputation estimate is unchanged up to $D_*$.

For the redundant expansion the index submitted to the original table is $\sum_j v_j x_j$. Its norm is at most $s R U$. The free coefficient is at most $U$. All adjusted net indices are integer affine forms with absolute values $D_*$ on the search ball. Substitution preserves the integer-valued quadratic degree of net exponents and the affine form of window constraints. The large factors $B^j$ occur only in the single interval form $F$, which has polynomial bit length. In particular the power bounds for the net do not contain $B^s$. Writing $Y=2^{n/d}$, the source estimates remain
$$
      D_*\big(Y^6+Y^{3+o(1)}n^{(1/2+o(1))d}\big).
$$
Trial calls, full-table recovery or redundant expansion, and the final search multiply this by at most $D_*$. The source working space remains $2^{O_C(s)}$.

## 4. Counting the shorter relations

For the initial table put $h=s-t$ and $V=B/2^{100}$. The elementary Gaussian bound used in `ulmer-specialization.md` §4 gives
$$
 \#\{z\in\mathbb Z^h:\|z\|\le R\}
 \le e^{\pi s}(1+V)^h
 \le 2^{n-t\lceil n/s\rceil+O(s)}
 \le 2^{n-(C+4)X+O_C(s)} .
$$
The first factor uses $R^2=sV^2$, even though the dimension is now $h$. The last step follows from $n/s\ge\sqrt n-1$. Sections in a prefix inherit the source's independence. For each fixed nonzero vector the height and pole argument of `ulmer-specialization.md` §§3–4 or `affine-cubic.md` §§4–5 excludes at most $2^{O(s)}$ isomorphism classes per fixed choice of table parameters. The coefficients still have $O(s)$ bits and the shorter prefix adds no possible reorderings. The Legendre construction has $2^{O(s)}$ choices in total. In the affine construction §5 below uses at most $2^{X+O(1)}$ shifts, with the remaining choices costing $2^{O(s)}$ per shift. Hence all short-relation failures together account for at most
$$
             q\,2^{-(C+3)X+O_C(s)} .
$$
The fallback in §2 works for any input point after this test, so the estimate requires no union bound over input points.

## 5. Affine coverage at higher moments

This section is needed only for the affine construction. Its original second moment leaves a larger exceptional set when $C$ is large. Use $L=2^{\lceil X\rceil}$ distinct admissible shifts from `affine-cubic.md` §3 and the first usable specialization in this order. A shift costs $2^{O(s)}$ time to try, by factoring a degree $M=k(k^2-1)=2^{O(s)}$ equation. Stop on the first successful coverage test, before the short-relation test. This is $2^{X+O(s)}$ preprocessing time and $2^{O(s)}$ space by streaming. Only one table is submitted to the expensive counting procedure.

Fix the field presentation and the root permutation first. Choose the source's constants $h_i$, $\rho$, label order and shift list before reading the parameter $w$. In the notation of `affine-cubic.md` §1, write the three roots as $e_i=A h_i^2+B h_i+C_0$ and use $w=B/A$ for $A\ne0$. Here $A,B$ are local interpolation coefficients. An affine coordinate change $e_i\mapsto c e_i+b$ with $c\ne0$ multiplies both by $c$, so $w$ is unchanged. There are only constantly many root orderings and twists. The analogous Legendre normalization in §4 already counts the choices of roots, label offsets and signs in the source.

Denote the rational maps in equation (8) of that source by $f_u$, and count their rational fibers by $N_u(w)$, assigning zero at the discarded branch value $-u$. Work over the affine $w$-line. Each map is geometrically Galois of degree $M$ with group $\mathrm{PGL}_2(\mathbb F_k)$, branched only at $\infty,-u$. The source proves that the inertia at $-u$ normally generates the group. For *any fixed number* of distinct shifts the geometric function fields are linearly disjoint as a family. Indeed the compositum of the preceding covers is unramified at the new $-u$. Its intersection with the new cover is Galois over the base and the quotient kills that inertia. The intersection is therefore trivial over the base.

For $b$ distinct shifts, on deleting all their branch values the fiber product is smooth and geometrically irreducible. Its smooth projective model has genus $O_b(M^{2b})$. For example in affine coordinates $(w,t_1,\ldots,t_b)$, clear the individual denominators in $w=f_{u_i}(t_i)$. The closure of the component over the open set has degree at most $(M+1)^b$ by Bézout. A generic birational plane projection over the algebraic closure and the plane arithmetic genus bound give the estimate. The affine $t_i$ suffice because their points at infinity map to infinity. At most $(b+1)M^b$ geometric points lie over the deleted base values. Applying Hasse–Weil and dividing by $q$ yields
$$
 \mathbb E_w\prod_{i=1}^{b}N_{u_i}(w)=1+O_b(M^{2b}/\sqrt q).
$$
The empty product is exactly one.

To handle repeated shifts, let $c_u$ be the number of geometric deck transformations fixed by the field Frobenius. Every nonempty rational unramified fiber contains a rational point. Acting on that point identifies the whole geometric fiber with the deck group compatibly with Frobenius, since the action is simply transitive. Thus $N_u(w)$ is either zero or $c_u$, where $1\le c_u\le M$. This also holds with the convention at the discarded value. It follows that for each fixed $r$ all joint monomials of degree at most $2r$ have the same expectation, up to $O_r(M^{O(r)}/\sqrt q)$, as independent variables $Z_u$ taking value $c_u$ with probability $1/c_u$ and zero otherwise. This follows by reducing powers via $N_u^j=c_u^{j-1}N_u$ for $j\ge1$.

In the expansion of the independent centered moment of order $2r$, a word with any singleton index has expectation zero. The other words use at most $r$ shifts, so there are $O_r(L^r)$ such words, each bounded in magnitude by $M^{2r}$. Expanding the original centered moment with the previous error bound now gives
$$
 \Pr_w\{\textstyle\sum_u N_u(w)=0\}
 \le \mathbb E_w\left(\frac{\sum_u (N_u(w)-1)}{L}\right)^{2r}
 \le O_r\left(\frac{M^{2r}}{L^r}+\frac{M^{O(r)}}{\sqrt q}\right).
$$
Choose the fixed integer $r=\lceil C\rceil+2$. Since $\log_2 M=O(s)=o(X)$, the last bound is $O_C(2^{-CX})$. Each $w$ gives at most six isomorphism classes for a fixed root permutation in the source parametrization. The excluded $A=0$ case contributes a bounded number. This proves the claimed total after §4.

## 6. Scope and a finite check

The exact elementary reduction uses only an additive map into a finite abelian group. The companion test `test_small_characteristic_reserve.py` exercises table completion, rejection witnesses, redundant expansion including noncoprime multipliers, and the independent-moment comparison in tiny models. It does not implement the net-counting oracle or verify the source geometry. Running `python3 -B test_small_characteristic_reserve.py` checked 976 full tables, 730 partial tables (44 with a noncoprime multiplier), 19,710 values, 4,544 out-of-order expansions, and centered moments of orders 2, 4 and 6.

The extra columns consume one binary branch per column per block. The present space estimate therefore supports $t=O(\sqrt{\log n})$. A constant fraction of the table would exceed it. Removing every exception and reducing the exponent to $1/3$ remain open here.
