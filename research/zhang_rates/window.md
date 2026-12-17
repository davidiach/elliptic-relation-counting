# Fewer scale groups in joint Gaussian interval sums

This is a mathematical refinement of [Zhang, §9](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex). It uses the short-box and unrestricted Gaussian routines in that work. The quantity improved is the number of scale groups, with the same inner summation ranges and precision budgets. The explicit single-tape leading constant remains $\sqrt{12}$. This note is a written proof.

## Statement

Let $G,Q$ be rational quadratics in $s$ variables, with positive definite quadratic part for $G$, $\min G\ge-b$ and $\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}\le2^b$. Let $p_i$ be integral affine functions and $I_i=[a_i,a_i+L_i)$ integer intervals of positive lengths. Suppose $d\ge1$, the data length and nonnegative integers $M,b$ are polynomial in $n$. Write $L=\max_i L_i$ and $T=M+b+d+32$. Unsubscripted logarithms have base two.

One can approximate
$$
\sum_{z\in\mathbb Z^s} e^{-\pi G(z)+2\pi iQ(z)}
                    \prod_{i=1}^d 1_{I_i}(p_i(z))
$$
to absolute error $2^{-M}$ using at most
$$
N_T=\prod_{i=1}^d\left(1+2\left\lceil\log_T(2A L_i)\right\rceil\right)
$$
groups, where $A$ is the least power of two with $A^2\ge4T$. With Zhang's routines the time bound is
$$
2^{O(s+d\log\log(n+4))}n^{O(1)}
\left(1+\frac{\log(2L)}{\log T}\right)^d ,
$$
and working space is $2^{O(s+d\log\log(n+4))}n^{O(1)}$ bits. If $T$ is small, first increase the precision parameter $M$ by $n$ to get the same displayed bound with $\log(n+2)$ in place of $\log T$. The comparison with identical inner ranges below uses the original, unpadded $M$.

## Proof

Write $\Phi(x)=\int_{-\infty}^x e^{-\pi u^2}du$ and $F=\Phi-1/2$. For a single interval put $\beta=a_i-1/2$. Replace its indicator by
$$
E_\sigma(p)=\Phi((p-\beta)/\sigma)-\Phi((p-\beta-L_i)/\sigma)
$$
at the last width in $\sigma_j=L_i/T^j$, $0\le j\le\lceil\log_T(2A L_i)\rceil$. At every integer the minimum standardized distance to a boundary is at least $A$. The two tails together are at most $e^{-\pi A^2}<2^{-4T}$. Each smoothed indicator is in $[0,1]$, so the total weighted error is below $d2^{b-4T}$.

Telescope the smoothed interval from $j=0$ to its last width. Separate the two boundary terms of every successive difference. At the coarse width the factor is $F(x)-F(x-1)$. At a refinement it is, up to sign,
$$
 F(Tx)-F(x),\qquad x=(p-e)/\sigma_{j-1},
$$
where $e$ is a half-integer boundary. **The damping uses the coarser coordinate $x$.** Because $F$ is odd and increasing, $|F(Tx)-F(x)|\le\int_{|x|}^\infty e^{-\pi u^2}du\le e^{-\pi x^2}/2$. Both factor types thus satisfy the original envelope $32e^{-\pi x^2/4}$. This gives exactly the group count $N_T$ prior to any pruning.

For the comparison fix the original dyadic count $N_2$ defined by the same product with logarithm base two and with $A$ unchanged. Since $N_T\le N_2$, use the same dyadic precision schedule in both runs.
$$
\Lambda=M+b+5d+\lceil\log N_2\rceil+32,\qquad
l_0=1024\Lambda,\quad P=16l_0,\quad R=P+b+20d+32 .
$$
For a group, multiply by $\exp(-\pi\epsilon\sum_i x_i^2)$. The envelope proves analyticity for $\Re\epsilon>-1/8$ and modulus at most $2^{b+5d}$. Consequently the original $l_0+1$ damping nodes $2+j/(64l_0)$ suffice. On the circle of radius $2+1/16$ about $2$ the interpolation remainder at zero is at most $33\cdot2^{b+5d}(129/131)^{l_0+1}<2^{-10\Lambda}$. The sum of absolute Lagrange weights is at most $(258l_0)^{l_0}/l_0!<2^{10l_0}$, so error $2^{-P}$ per node propagates to at most $2^{-6l_0}$.

### A wider physical grid at the same frequency cutoff

Let $D=8R\lfloor\sqrt R\rfloor$ and keep the original $J=8R^2$. The new spacing is $1/D$. For $r_j=2j+1$, $\mathrm e(v)=e^{2\pi i v}$ put
$$
\mathcal F(u,v)=
 \sum_{j=-J}^{J-1}e^{-\pi r_j^2/(4D^2)}
 \frac{\mathrm e(r_j u/(2D))-\mathrm e(r_j v/(2D))}{\pi i r_j}.
$$
For $(u,v)=(Tx,x)$ or $(x,x-1)$ and $\epsilon\ge2$,
$$
e^{-\pi\epsilon x^2}|\mathcal F(u,v)-F(u)+F(v)|<2^{-2R}.
$$

Indeed $R\ge T\ge32$. For $|x|\le\sqrt R$ every point $w$ between the endpoints has $|w|\le R^{3/2}\le D/4$. Poisson summation of the infinite half-integer grid gives $\sum_{k\in\mathbb Z}(-1)^k e^{-\pi(w-kD)^2}$ for the derivative in the first endpoint. The terms with $k\ne0$ have total modulus at most $4e^{-\pi(3D/4)^2}$. The omitted frequency tail has modulus at most
$$
\frac{2}{D}e^{-\pi(J/D)^2}+2\int_{J/D}^{\infty} e^{-\pi v^2}dv
\le4e^{-\pi R},
$$
since $J/D\ge\sqrt R$. Integration over length at most $2R^{3/2}$ bounds the error by $16R^{3/2}e^{-\pi R}<2^{-2R}$. When $|x|>\sqrt R$, the crude estimate $(4J+1)e^{-2\pi R}<2^{-2R}$ suffices. Both numerical inequalities hold at $R=32$ and the ratios to $2^{-2R}$ decrease thereafter.

The damped products therefore incur error at most $d2^{b+d-2R}<2^{-P-6}$. The grid passes rational affine endpoints, with the same odd indices and coefficients $1/(\pi i r_j)$, to Zhang's joint reciprocal interpolation. Its analyticity and modulus estimates depend on $J$, $b$, $d$ and $P$. The real phases still have modulus one. In particular
$$
 B_2=2^b(8J)^d,\quad l_1=8(P+\lceil\log B_2\rceil+32),\qquad
 P_j=64J+4l_1+j\quad(0\le j\le l_1)
$$
are unchanged. At each node the denominator replacement is the same finite geometric sum over $0\le k<P_j$. Its arguments are quadratic after multiplication of affine endpoints by $r_j$. The real exponent is $G+\epsilon\sum x_i^2+\sum r_j^2/(4D^2)$, so the added squares are nonnegative. The short-box lemma applies with exactly the former bounds $-J\le j_i<J$, $0\le k_i<P_j$.

For clarity, the reciprocal interpolation error bound $2B_2(5/9)^{l_1+1}<2^{-P-6}$ follows on the original contour for $t/(\mathrm e(r_j t/2)-1)$, where only the unchanged cutoff $J$ enters. Requesting the original $P+12+\lceil\log([2(64J+5l_1)]^{l_1})\rceil$ bits per short-box sum bounds propagated error by $2^{-P-12}$, including all endpoint choices with total external absolute weight at most one. These errors leave room for rounding within $2^{-P}$ at each damping node. Finally
$$
d2^{b-4T}+N_T(2^{-10\Lambda}+2^{-6l_0})+2^{-M-2}<2^{-M}.
$$
All new rationals have polynomial bit length since $T^{\lceil\log_T(2A L_i)\rceil}\le2T A L_i$. This proves the claimed bit bounds by processing one group at a time.

## What improves

Consider the unpruned nested loops of §9 and count one completed scale group at the common schedule above. Each group uses $(l_0+1)(l_1+1)2^d$ short-box calls with the same endpoint bounds, the same number of variables and the same output precisions. In particular the ratio of **short-box calls** is exactly $N_2/N_T$. This removes ambiguity from the hidden constants in the two bit-cost bounds. In a padded upper-bound calculation one may multiply either count by the same worst-case cost over the joint set of admissible rational data. Actual data-dependent costs of individual lattice calls may differ.

For $T\ge32$, $\log(2A L_i)\ge\frac12\log T$. Therefore
$$
 (c\log T)^d \le N_2/N_T\le (C\log T)^d
$$
for absolute positive $c,C$ (for instance $c=1/4$, $C=2$). In the case $d\asymp\sqrt{n/\log n}$ and polynomially bounded $M,b$, $T=n^{\Theta(1)}$. This reduces the binary logarithm of the short-box call count by $d\log\log n+O(d)$. When all $\log L_i\asymp\sqrt{n\log n}$, the old count has logarithm $\frac d2(\log n+\log\log n)+O(d)$ and the new one has $\frac d2(\log n-\log\log n)+O(d)$. This comparison concerns the stated interval subproblem with $d$ actual windows.

The saving is $o(\sqrt n)$ in that logarithm. It fits within both the $2^{O(d\log\log n)}$ allowance of the short-box lemma and the $2^{O(\sqrt n)}$ allowance of Zhang's elliptic-curve cost analysis. No smaller leading constant or unconditional wall-clock speedup follows.

### Relation to the earlier bounds

[Zhang’s global window note](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/global-windows.md) proves a lower bound $(\Omega(\log L/\log n))^d$ under local analytic and decay assumptions with polynomial budgets and uniform high accuracy. The exact factors here fit those hypotheses in that regime. At each boundary the width is the coarse scale, and in a strip of normalized imaginary width $1/T$ both arguments of $F$ have imaginary part at most one. Their magnitudes are bounded by integrating the Gaussian vertically from the real axis. The other axes remain real. The number of groups has polynomial logarithm. Thus this uniform scale construction matches the dependence on $L,n$ of that model up to constants per axis for $T=n^{\Theta(1)}$ and long, equal lengths. The model requires pointwise accuracy on independent coordinates. The Gaussian sum error alone is a weaker requirement. For instance, take $M=n^2$ in the elliptic-curve regime, with the original polynomial $b$. For the exact smoothed factors, the note's analytic budget $P_*=T^2$ then absorbs the aggregate absolute bounds $32^d N_T$, the allowed imaginary radius $1/P_*$ is smaller than $1/T$, and $d2^{-4T}<1/(4(16P_*)^d)$ for sufficiently large $n$. Section 10 of that note instead uses dyadic scales and filters them using the particular lattice image. Its gain is sensitive to that image. No image-size hypothesis is used here.
