# A limitation of smooth slope telescoping

At fixed Laurent index and energy, the two reflections in [Zhang’s centered cone, §§1–2](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/centered-cone.md) allow changes to the endpoint functions. One might smooth both endpoints, use a short telescoping chain of smooth slope differences and implement each difference by integrating a Gaussian over a bounded range of centers. There is a limitation to this particular strategy even on the required cone support.

Write $\Phi(t)=\int_{-\infty}^t e^{-\pi v^2}dv$. Take $d$ copies of the quotient for one odd $b\ge 3$, and suppose $K\ge256db^2$. Use the centered variables
$$
 W=w-(b-1)/2,\qquad x=\ell-1/2-bW/(b^2-1),\qquad y=\nu-W/(b^2-1).
$$
On $x<0<y$, the centered cone difference is one. At $W=0$ its energy $e$ satisfies $2e+1/4=x^2+y^2+2b|x|y$.

On each axis consider a chain $A_j=\alpha_j y+\beta_j x$, $0\le j\le N$, with nonnegative coefficients, $\alpha_j$ nonincreasing and $\beta_j$ nondecreasing. Its endpoints are $A_0=y/\sigma$, $A_N=x/\tau$ with $0<\sigma,\tau\le\sqrt K/b$. Set $f_j=\Phi(A_j)-\Phi(A_{j+1})$ for $0\le j<N$. Chains may differ across axes. The model expands the product of the telescoping sums into groups $\prod_i f_{i,j_i}$.

**Claim.** Suppose a retained group can be used at a test point only if $|A_{i,j_i}|, |A_{i,j_i+1}|\le P$ there for every axis, with $P\ge1$. Suppose the retained group sum approximates the full smooth product pointwise within $(8N_*)^{-d}$ strictly, where $N_*$ bounds all chain lengths. Then at least
$$
 \left(\frac{\max(0,m-2a+1)}{2+\log_2(4P)}\right)^d,
 \qquad m=\lfloor\log_3 b\rfloor,\qquad a=\lceil\log_3(32\sqrt d)\rceil,
$$
distinct groups must be available. In particular with $\log b=\Theta(\sqrt{n\log n})$, $d=\Theta(\sqrt{n/\log n})$ and $N_*,P$ polynomial in $n$, error $2^{-n}$ requires at least $n^{(1/2-o(1))d}$ groups.

**Proof.** Set $H=\lfloor\sqrt K/(8b\sqrt d)\rfloor$. For $a\le t\le m-a$ take
$$
 W=0,\qquad x_t=-H3^{m-t}-1/2,\qquad y_t=H3^t .
$$
These are actual lattice indices. They give $2e+1/4\le9H^2b^2$ since $|x_t|\le2H3^{m-t}$ and $3^m\le b$. Every Cartesian product of these points has total energy in $[0,K]$. Also $H\ge\sqrt K/(16b\sqrt d)$, so $A_0\ge2$ and $A_N\le-2$. In particular $\Phi(A_0)>7/8$ and $\Phi(A_N)<1/8$.

Stop at the first chain value with $\Phi(A_j)<3/4$. The preceding consecutive drops, including the drop to that value, sum to more than $1/8$. Thus at each test point some index $j$ has $f_j>1/(8N)$ and $\Phi(A_j)\ge3/4$. Since $\Phi(0)=1/2$ and $\Phi'\le1$, we have $A_j\ge1/4$. Choose such an index on every axis. All products are nonnegative on these tests, so the resulting group must be used at this point to attain the specified accuracy.

For a fixed $j$, the positive part of $A_j(x_t,y_t)$ grows by at least a factor of three at each step after it becomes positive, because $y_{t+1}=3y_t$ and $x_{t+1}>x_t$. The band $1/4\le A_j\le P$ therefore contains at most $1+\log_3(4P)$ of the test values. Each fixed group can cover at most $(2+\log_2(4P))^d$ points selected in the preceding paragraph. Counting proves the claim.

The bounded-argument condition describes direct use of both sigmoid endpoints in a common polynomial range. A method that extracts saturated constants separately, a signed recombination across groups, or cancellation after summing the lattice may evade the condition. This is a restriction on a pointwise proof strategy only.
