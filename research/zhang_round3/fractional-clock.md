# Packing several Laurent indices into one radix change

This sharpens [the joint-index argument](../zhang_next/joint-clock.md). All logarithms in the cost analysis are to base two. Symbols $p,m$ in this note are local to the packing construction and denote the digit count and its ratio to the number of angles. Use its hypotheses, explicit inputs, notation, cited analytic lemmas and polynomial-space model. This is a written proof. The new ingredient is an integer linear reindexing with a nonintegral average number of digits per angle.

## Result

Write $X=\sqrt{n\log_2 n}$. The resulting leading coefficient in $\log_2 T$ is at most
$$
 C_* = \sqrt{18+6/m_*}+\sqrt{16m_*+40+24/m_*}
      =13.6346044332\ldots,
$$
where $m_*=1.4880508680\ldots$ is the unique root in $(\sqrt{3/2},2)$ of
$$
 (8m^2-12)^2(18m+6)=9(16m^2+40m+24).
$$
A simpler fixed choice of $3$ digits per $2$ angles gives $\sqrt{22}+\sqrt{80}=13.6346876698\ldots$. Both improve on $3\sqrt{21}$ with the same $n^{O(1)}$ workspace. The exponent in $L[1/2]$ stays unchanged.

## 1. Two angles in three digits

Let $W$ bound the absolute values of the Laurent indices $w=b\ell+k$. Set $R=\lceil W^{1/3}\rceil$. For a pair of indices write
$$
 w_1=Rz_1+z_2,\qquad w_2=Rz_2+z_3,\qquad 0\le z_3<R^2.
$$
This has precisely one integer solution for every signed pair. First take $z_3$ congruent to $w_2-Rw_1$ modulo $R^2$, then recover $z_2$ and $z_1$ in that order. Each digit has size $O(R^2)$. The extra variable and interval are shared between the two angles. The coupled indexing works because only the linear forms $w_i$ enter the angle powers. All original $\ell_i,\nu_i$ stay in the sum, with $k_i=w_i-b_i\ell_i$ substituted in the sign, the energy and the Gaussian control.

## 2. A balanced integer kernel

Let $t$ be the number of angles in a block, $1\le s\le t$, $p=t+s$, $m=p/t$. Choose $R$ to be the smallest positive multiple of $(p!)^2$ at least $\max(4s,W^{1/p})$. For $z\in\mathbb Z^p$ define
$$
 (Az)_j=\sum_{a=0}^s {s\choose a} R^{s-a}z_{j+a},
                  \qquad 1\le j\le t.                                \tag{1}
$$
This map is onto $\mathbb Z^t$. One can set its first $s$ input entries arbitrarily and solve forward since the last coefficient in each row is one.

For $1\le i\le s$ define a rational polynomial
$$
 P_i(x)=\prod_{a=1}^{i-1}\frac{x-a}{i-a}
        \prod_{b=t+i+1}^{p}\frac{x-b}{i-b}.
$$
It has degree $s-1$ and $P_i(i)=1$. Define kernel vectors $v_i$ by
$$
 v_i(j)=(-R)^{j-i}P_i(j),\qquad 1\le j\le p.
$$
The entries preceding $i$ vanish, the entry at $i$ is one, and those after $t+i$ vanish. The absolute denominator before cancellation is $(i-1)!(p-i)!/t!$, dividing $(p!)^2$. Therefore all entries are integers. Substitution in (1) gives a scalar multiple of the $s$th forward difference of $P_i$, identically zero. These vectors form an integer basis of the kernel because their first $s$ entries form a triangular matrix with unit diagonal, and a kernel vector vanishing in its first $s$ entries vanishes everywhere by the forward recurrence.

The last $s$ entries also form a triangular matrix. Its diagonal has absolute values
$$
 H_i=R^t |P_i(t+i)|
     =R^t\frac{\binom{t+i-1}{i-1}}{\binom{p-i}{s-i}},
                 \qquad 1\le H_i\le 2^p R^t.                      \tag{2}
$$
For each $w\in\mathbb Z^t$, the following conditions give a unique $z\in\mathbb Z^p$:
$$
 Az=w,\qquad 0\le z_{t+i}< H_i\quad(1\le i\le s).                  \tag{3}
$$
Starting with any integer lift, reduce entry $t+i$ modulo $H_i$ by adding an integer multiple of $v_i$, in order $i=s,s-1,\ldots,1$. Already reduced entries are unchanged. For uniqueness consider the last nonzero coefficient of a kernel difference in the basis $v_i$. The corresponding final entry would differ by a nonzero multiple of $H_i$, impossible in its interval.

If $\max_j|w_j|\le W$, then $|z_j|\le 2^{p+1}R^t$ for all $j$. For the last $s$ entries this follows from (2). For $j=t,\ldots,1$ use
$$
 z_j=R^{-s}w_j-\sum_{a=1}^s\binom{s}{a}R^{-a}z_{j+a},
 \qquad (1+1/R)^s-1\le e^{1/4}-1<1/2,
$$
together with $W/R^s\le R^t$. This recurrence also shows that $z\mapsto(Az,z_{t+1},\ldots,z_p)$ is invertible over the reals with inverse of bounded maximum row sum.

## 3. Use in the polynomial-space sum

Take $t\le\lceil\log_2 n\rceil$, $W=3Y\lceil\sqrt K\rceil+1=B^{1+2u+o(1)}$ and $K=B^{2+2u+o(1)}$ as in the joint-index argument. Rounding $R$ costs at most $O(tp\log(2p))=o(X)$ extra bits in $R^t$, so
$$
 2^{p+1}R^t\le B^{(1+2u)/m+o(1)}.
$$
Group consecutive quotient indices into full blocks of $t$. Use the individual two-digit construction on fewer than $t$ remaining angles and the $o(a)$ ordinary positions. Their digits fit the same asymptotic bound since $m\le2$. For the ordinary positions one may enlarge the common bound $W$ by a constant factor.

On each block keep $\ell_j,\nu_j$, substitute $k_j=(Az)_j-b_j\ell_j$, and impose the $s$ intervals in (3). This is a bijection for coupled supports as well, by applying (3) after fixing all original indices. Every slope half-plane and sign remains affine in the required coordinates, and the total energy is still integer-valued quadratic. In $U_i^{v_i(x) (Az)_j}$ absorb all fixed integer coefficients into the units before truncation. All remaining monomials have the form $z_h$ or $z_h x_r$ in addition to the pre-existing scalar quadratics. The number of bases is polynomial and their fixed exponents have polynomial bit length. In particular with $1<m\le2$ and $u\ge1$ the shifted unit exponent budget can be taken as
$$
 J=B^{1+(1+2u)/m+o(1)}.
$$
For arbitrary $u>0$ the exponent is the maximum of this exponent and 2. The lift still uses the separate energy weight.

In the modified Gaussian control of the joint-index proof replace the sum of squared normalized remainders by a sum of $(z_{t+i}/H_i)^2$ over all final entries, with the original normalization by twice one plus the total number of remainders, meaning $2(1+\#\text{remainders})$. Keep the corresponding terms for leftover positions. The real map to the old coordinates and these unscaled final entries is invertible by (1) and the backwards recurrence. Its norm and inverse norm, as well as all interval endpoints, are at most $2^{O(X)}$. Even the forward coefficients have this bound since $2^sR^s\le2^{O(X)}$. The old bounds on $|E|$ and $\|x\|^2$ persist on the new sublevel sets. This verifies the hypotheses used for flat-top replacement and the positive definite interval lemma. The original, auxiliary and frequency loops remain the same.

Each full block has $2t+p$ variables besides the scalar coordinates. There are $t$ slope intervals and $s$ final-entry intervals, a total of $p$. Consequently
$$
 D+s_{\rm intervals}\le a+(2+2m)d+o(a).
$$
With $d=\lceil a/u\rceil$, the analytic cost at $u\ge1$ is at most
$$
 B^{A(m,u)+o(1)} n^{(a+(2+2m)d)/2+o(a)},\qquad
 A(m,u)=9+3/m+(4+6/m)u.                                          \tag{4}
$$
Indeed the outer factors are still $(KJ)J^2(KB^2)$. Since $J\lesssim K$, all remaining terms are bounded by $K^7B^{o(1)}$ as before. Block formation and the arithmetic of (1)–(3) use polynomially many polynomial-bit registers. The formal existence proof of the unique lift does not require enumeration of digit arrays.

## 4. Optimization and uniformity

Write $A_0=9+3/m$, $A_1=4+6/m$ and $d_0=2+2m$. The analytic leading coefficient for $a\sim c\sqrt{n/\log_2 n}$ is
$$
 (A_0+A_1u)/c+(1+d_0/u)c/2.
$$
Minimizing over $c,u>0$ gives $c=\sqrt{2A_0}$ and $u=\sqrt{A_0d_0/A_1}$, with value
$$
 C(m)=\sqrt{2A_0}+\sqrt{2A_1d_0}=\sqrt{18+6/m}+\sqrt{16m+40+24/m}.
$$
This follows by applying AM–GM to $A_0/c+c/2$ and $A_1u/c+d_0c/(2u)$ separately. The chosen $u$ exceeds one. The other coefficient $14(1+u)/c$ is strictly smaller because
$$
 2A(m,u)-14(1+u)=4+6/m+(12/m-6)u>0 \quad(1\le m\le2)
$$
and at the optimum $C(m)c=2A(m,u)$.

The derivative of $C(m)$ is negative up to $\sqrt{3/2}$. Above this point its sign is that of
$$
 (8m^2-12)\sqrt{\frac{18m+6}{16m^2+40m+24}}-3.
$$
The first term increases strictly, since the logarithmic derivative of $8m^2-12$ is greater than $2/m$ and that of the denominator square root is less than $1/m$. It exceeds three at $m=2$. This gives the stated unique minimizer, even over all real $m\ge1$ for this cost expression.

To obtain one uniform schedule choose $t=\lceil\log_2 n\rceil$ and approximate $m_*$ by a rational $r_t$ within $1/t^2$ by bisection on $[5/4,2]$. Choose $p$ nearest to $r_t t$ with $t<p\le2t$. For large $t$, $|p/t-m_*|\le1/(2t)+1/t^2$. Then $m=p/t\to m_*$, and the square roots for $u,c$ may also be evaluated to vanishing relative error before rounding the corresponding dimensions. All rounding losses above are uniform on this sequence, $t=o(a)$, and the number of auxiliary digits per block does not multiply the number of branch choices. This proves the claimed limiting coefficient in polynomial space, subject to the same analytic and algebraic inputs as the joint-index proof.

## 5. Checks

[PairDigits.lean](PairDigits.lean) checks §1 for every positive integer radix, including the bounds, preservation of arbitrary finite weighted sums and the strict improvement at the fixed pair schedule. [check_fractional.py](check_fractional.py) exercises §2 with signed blocks and independently computes the optimized clock. The longer-block argument and end-to-end complexity estimate remain written proofs.
