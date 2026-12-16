# A matching limit for one class of Laurent encodings

The [block construction](fractional-clock.md) uses about $1.488$ digit variables per Laurent index, plus equally many affine intervals after including the slope tests. Here is a reason to look beyond these variables for the next improvement. **This is a limit on a representation and its prescribed accounting.** It is neither a lower bound for the discrete logarithm problem nor a lower bound on algorithms using Gaussian sums.

## 1. One slice with many indices at exactly the same energy

In the [finite cone](../zhang_next/joint-clock.md) take $d$ quotients with multipliers $b_i>0$, set $\nu_i=0$ and fix every $\ell_i=L_0=\lfloor\sqrt{K/d}\rfloor\ge 2$. The total energy is $dL_0(L_0-1)/2\le K$ for every vector of Laurent indices $w$. Set the remaining energy contributions to zero. Since $k_i=w_i-b_iL_0$, the individual sign is exactly
$$
 1_{w_i-b_i/2<0}-1_{w_i-b_iL_0<0}
 =-1_{\lceil b_i/2\rceil\le w_i<b_iL_0}.
$$
The product of signs is a nonzero constant on the integer box $F$ given by those inequalities and vanishes elsewhere. The factor $(-1)^{\ell_i+\nu_i}$ is constant. In particular a total-energy restriction cannot select a smaller set on this slice.

We study identities of the selector itself, before any cancellation between different $\ell,\nu$ or after summing over $w$. We may multiply by an arbitrary function nonzero at every point of $F$. For $b_i=B^{u+o(1)}$ uniformly, $K=B^{2+2u+o(1)}$, and $d=B^{o(1)}$, the cardinality of $F$ is
$$
 |F|=\prod_i\big(b_i L_0-\lceil b_i/2\rceil\big)
     =B^{(1+2u+o(1))d}.                                             \tag{1}
$$
This is a worst-case input for the encoding of $d$ **independent** quotients of this scale. No claim is made that every branch in a discrete-logarithm reduction has such multipliers or that the slice survives all subsequent summations.

## 2. A finite-difference argument

Over a field, consider a finite sum of terms on $\mathbb Z^d$ of the form
$$
 f(w)=\sum_{\substack{z\in\mathbb Z^p\\Az+a=w}}
 P(z)\,\psi(z)\prod_{i=1}^{s}1_{I_i}(C_i z+c_i).                   \tag{2}
$$
Here $A,C_i$ and offsets are integral, $P$ is a polynomial over the field, $I_i$ are bounded integer intervals, and $\psi$ is periodic modulo a fixed positive integer in all coordinates. This allows rational quadratic phases over the complex numbers. Each individual fiber must contain only finitely many nonzero summands. The matrices, dimensions and weights may differ from term to term.

**Lemma.** If the sum of the terms has finite support, the terms with $\operatorname{rank}_{\mathbb Q} C<p$ sum to zero. In particular the other terms, each with at least $p$ intervals, reproduce the entire signal.

**Proof.** The terms of full column rank have finite support since a bounded set of interval values has bounded inverse image under an injective real linear map. Subtract them. For each rank-deficient term choose $0\ne v\in\mathbb Z^p$ with $Cv=0$ and scale it by the period of $\psi$. If $Av=0$, a single nonzero contribution would recur infinitely often in the same fiber. Indeed along $z+\mathbb Z v$ the polynomial is either periodic in positive characteristic or has only finitely many roots in characteristic zero unless identically zero. This contradicts the finite-fiber requirement.

If $Av\ne0$, translating a fiber by $jv$ preserves every test and periodic factor. Thus $(T_{Av}-1)^{\deg P+1}$ kills the projected function, with $T_h f(w)=f(w+h)$. To justify the subtraction one need only take the union of the finitely many nonzero supports of the translated sums used in the difference, pulled back to one fiber. Every point in this union contributes its full polynomial difference, with zero terms included. Zero polynomials may be omitted. The product of these commuting operators kills the residual. Each $T_h-1$ with $h\ne0$ is injective on finitely supported functions, since a nonzero invariant value would recur on an infinite line. The residual is therefore zero.

## 3. Consequence for the cost expression

Suppose the number of terms is $B^{o(d)}$ and every full-rank term uses at most $md+o(d)$ digits bounded by $B^{v+o(1)}$ on its contributing support. At least one full-rank term must supply at least $|F|/B^{o(d)}$ different points of $F$. For that term write $m'=p/d$. Counting its possible digit vectors in (2) gives
$$
  m'v\ \ge\ 1+2u-o(1),\qquad s\ge p.
$$
For bounded $m'$ we also have $m'\ge1-o(1)$, since an affine image of rank $r\le p$ hits at most $\max_i(b_iL_0)^r$ points in the box. One can project injectively on $r$ output coordinates by selecting independent rows.

Under the **specific** rule of charging a common cross-product budget $J=B^{1+v+o(1)}$, keeping the $2d$ original $\ell,\nu$ coordinates, and charging $(KJ)J^2(KB^2)n^{(D+s)/2+o(a)}$ as in [the clock calculation](fractional-clock.md), this term has a budget at least as large in leading order as the expression there at $m'$. Minimization of that expression gives $13.6346044332\ldots$. The common budget and dimension rules are assumptions. This is a match for the powers in that accounting, not an assertion that the actual execution must spend the budget.

A different evaluation cost, exact identities only after summing different angular indices, unbounded domains with global Gaussian decay, signed cancellation valid only on a bounded test set, nonlinear output maps, or independent quadratic constraints may escape the argument. In particular no transfer of this bound to Zhang's unrestricted-space shell construction follows.
