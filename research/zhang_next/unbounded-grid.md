# Removing the frequency box

Here is a further reduction in the number of short-box paths in [the joint Gaussian interval routine](../zhang_rates/window.md). The Fourier indices become unrestricted lattice variables. The only remaining bounded auxiliary variables come from the finite geometric sums. This changes the subleading cost, with no change to the $L[1/2]$ constant.

Use $T,A,N_2,\Lambda,l_0,P,R,J,l_1,P_j$ as defined in the preceding note. Choose $C=\lfloor\sqrt T\rfloor$ in place of $T$ as the ratio of successive widths and $D=8R$. All precision and cutoff parameters are retained. For the finite grid proof, $|x|\le\sqrt R$ implies $|Cx|\le R$ and $|x-1|\le R$, so the integration path still lies in $[-D/4,D/4]$. Also $J/D=R$. Thus the preceding finite-grid proof still holds. The number of groups $N_C$ remains $(O(1+\log(2L)/\log T))^d$, at most $3^d N_T$ since $C^3\ge T$ for $T\ge32$.

## Interpolate first and extend only at the nodes

Retain the finite Fourier grid $-J\le j_i<J$ in the definition of the analytic function of the reciprocal-interpolation parameter. This keeps the contour argument and all error estimates valid. **Only at the rational interpolation nodes** $t=1/P_a$, replace the reciprocal of each odd frequency by the original finite geometric sum. For every odd $r$, including arbitrarily large ones, this gives
$$
 A(1/P_a,r)=-\frac1{2P_a}\sum_{k=0}^{P_a-1}\mathrm e(rk/(2P_a)),\qquad |A(1/P_a,r)|\le1/2 .
$$
Indeed the $P_a$-th power of the ratio is $-1$. Now extend all the Fourier indices $j_i$ to $\mathbb Z$. The infinite series evaluated at these nodes need not have an analytic continuation to the interpolation disk.

Write $w_j=e^{-\pi(j+1/2)^2/D^2}$. Monotonicity and comparison to the integral give
$$
 \sum_j w_j\le 2+D,\qquad
 \sum_{j\notin[-J,J)}w_j\le (2+2D)e^{-\pi R^2}.
$$
Each endpoint difference has absolute value at most two and is multiplied by a quantity of modulus at most $1/2$. For the full $d$-fold product, a union bound and the original Gaussian mass bound give total node error at most
$$
 2^b d(2+2D)(2+D)^{d-1}e^{-\pi R^2}.
$$
The joint extrapolation multiplies this by at most $W_2=[2(64J+5l_1)]^{l_1}$.

For explicit slack put $h=\log_2 R$. We have $R\ge2^{19}$ by the inherited schedule, $P,b,d\le R$ and
$$
 l_1=8(P+b+d\lceil\log_2(8J)\rceil+32)
$$
when $J$ is a power of two. In general use the right side as an upper bound because $\lceil d x\rceil\le d\lceil x\rceil$. Hence $l_1\le32Rh$, $2(64J+5l_1)\le2048R^2$, and $\log_2 W_2\le96Rh^2$. The remaining positive factors in the node error have logarithm at most $4Rh$. For $h\ge19$, $96h^2+4h+2<2^h$ (the ratio decreases thereafter). Since $P+12\le2R$, the propagated error is less than $2^{-P-12}$. This fits the rounding slack of the preceding note.

## Work saved

Put the $d$ unbounded frequency indices in the original Gaussian lattice with additional real exponent $\sum_i(2j_i+1)^2/(4D^2)$. The quadratic part remains positive definite, the minimum is still at least $-b$, and the mass bound increases by a factor at most $(2+D)^d$. Include that factor in all **internal** mass bounds of the short-box solver. This adds only polynomially many precision bits. The new phase is still rational quadratic in all variables, including the $d$ bounded geometric indices $0\le k_i<P_a$. Thus the lemma for short boxes of [Zhang §9](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex) applies with $s+d$ unrestricted variables and $m=d$ bounded variables, in place of $s$ and $m=2d$.

For an exact comparison fix one node, with box bound $B_0=P_a>J$ shared between both schemes. Use the same $\ell$ levels and final radius parameter $W_\ell$ in the lemma. Its unpruned expansion has $2^m3^{m\ell}$ sign and difference choices followed by enumeration of nonnegative integer vectors inside $\|v\|^2\le mW_\ell^2$. The count of final vectors for $m=2d$ is at least the count for $m=d$ by padding with zeros. Each level contributes two Fourier periods of the form $8h'(1+m_i)$, where $h'=2\ell+2$ and $m_i$ is nondecreasing in $m$. The initial ball period is nondecreasing too. For synchronized unpruned loops the ratio of old to new unrestricted Gaussian calls, including the group-count penalty, is therefore at least
$$
 \frac{N_T}{N_C}2^d3^{d\ell}\ge (2/3)^d3^{d\ell}.
$$
Here the old loops are those of the preceding note. The dimension of a final unrestricted call decreases from $s+2d+4d\ell$ to $s+2d+2d\ell$. When $d\asymp\sqrt{n/\log n}$, $P_a=n^{\Theta(1)}$ and $\ell=\Theta(\log\log n)$, the binary logarithm of the call-count saving is $\Omega(d\log\log n)$. The count assumes syntactic expansion before pruning. This is not a wall-clock comparison and the saving is still $o(\sqrt n)$ on the logarithmic scale.

## Why arbitrary scale gaps do not improve the leading term in this schedule

The following count covers varying refinements, including a different choice on each axis. Assume the full Cartesian product of the refinement terms is expanded. Count just the $3^{d\ell}$ sign and difference choices per group, ignoring signs from the initial endpoint selection. The result is a limitation of that explicit enumeration.

Take ratios $C_{iu}>1$ on axis $i$, and put $x_{iu}=\lceil\log_2 C_{iu}\rceil$. For a tuple $j$ of refinement choices, assume the short-box bound $B_j$ satisfies $\lceil\log_2(2B_j)\rceil\ge\max_i x_{i,j_i}$ and also $\lceil\log_2(2B_j)\rceil\ge h$ for a common positive integer $h$. Both hold for $B_j=P_a$ above, with $h=\lceil\log_2 T\rceil$. Let $k$ be least with $(5/3)^k\ge h$, $H=\lceil(5/3)^k\rceil$, and $\ell_j$ least with $(5/3)^{\ell_j}\ge\lceil\log_2(2B_j)\rceil$. Then
$$
 H^{2d}\sum_j 3^{d\ell_j}
 \;\ge\; 3^{kd}\prod_i\left(\sum_u x_{iu}^2\right).
$$
Indeed $\ell_j\ge k$, so $x_{i,j_i}\le H(5/3)^{\ell_j-k}$ and $25/9<3$ yield $3^k x_{i,j_i}^2\le H^2 3^{\ell_j}$. Multiply across axes and sum over tuples. [Tail.lean](Tail.lean) checks this integer argument for arbitrary finite families.

For a sharper real-variable version put $\alpha=\log_{5/3}3>2$. Directly,
$$
 \sum_j3^{d\ell_j}\ge
 \prod_i\sum_u\max(h,x_{iu})^\alpha
 \ge h^{d(\alpha-1)}\prod_i\log_2\Big(\prod_u C_{iu}\Big).
$$
Hence if every width must shrink by $2^{\Theta(\sqrt{n\log n})}$ and $h\asymp\log n$, the $C=\lfloor\sqrt T\rfloor$ schedule for $T=n^{\Theta(1)}$ attains this last count up to a constant per axis. In fact it uses $O(\sqrt{n\log n}/h)$ refinements per axis and $3^{\ell_j}=O(h^\alpha)$ for polynomial $B_j$. Taking a gap $2^{n^\delta}$ at every step for $0<\delta<1/2$ instead loses a factor $n^{((\alpha-1)\delta+o(1))d}$ in these sign paths alone. The comparison says nothing about methods summing many paths together, exploiting the actual support, or avoiding the short-box recursion.

[check_tail.py](check_tail.py) checks the finite size and error budgets for 225 synthetic parameter choices. It does not evaluate the full lattice sum.
