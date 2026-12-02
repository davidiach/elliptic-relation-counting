# One missing dimension at a predecessor hole

A single missing rational dimension makes the outcome depend on one selected row. Below are sufficient conditions for the two outcomes on the growing-arity schedule, and scaled examples realizing each. Existence of an infinite genuine family forcing the completed concentration parameter to zero remains open.

## The residual row

Use the native source-first order and the notation of `completed_basis.txt`. Subtract each block's first label. Write $P$ for the nonzero displacement modulo the prime order $r$, $j$ for the first active block, $k=1$ or $2$ for its fixed nonreference count at the critical fiber, and $N$ for the full reduced dimension. Assume the selected core rows span a hyperplane in the active coordinates over the rationals. Adjoin the first-use pivots of all earlier blocks to form a matrix $D$ with $N-1$ rows. These are all actual selected rows, even when some earlier-block pivots follow the one residual row in native order. Write $w$ for the remaining selected row.

On the active blocks take the primitive integer right null vector $u$ of the core. Set $z=1$ on nonreference boundary labels and zero on deeper labels. Extend both vectors to the earlier blocks by their unit pivots so that $Du=0$ and $Dz=k\mathbf{1}$. References have value zero. The extended $u$ is still primitive. Let $x$ be the vector of all normalized scalar labels. Define

$$
s=kx-Pz\pmod r,\qquad \beta=w u,\qquad \delta=k-wz.
$$

Every native row has scalar total $P$. Consequently $Ds=0$ and $ws=P\delta\pmod r$. Over the integers $\beta\ne0$ because the completed basis has full rational rank. The signed maximal minors of $D$ form a vector in its rational kernel. Their gcd $g>0$ gives that vector as $\pm gu$. Expansion along $w$ gives $|\det B|=g|\beta|$ for the completed matrix $B$.

If the selected core has equal rational rank and rank modulo $r$, its unit triangular extension gives $D$ rank $N-1$ modulo $r$. The nonzero $s$ spans its modular kernel, since its values on each deeper block are $kx$. In this case the outcome is determined exactly by $\delta$.

- If $\delta\ne0\pmod r$, the completed matrix is invertible modulo $r$, so every label has the same quotient class and $\eta=1$.
- If $\delta=0\pmod r$, $s$ annihilates the completed matrix. Each fixed value of $z$ gives distinct scores within a block. The unit-pivot extension gives $|z_i|\le 2\cdot3^{j-1}$, hence $\eta\le(4\cdot3^{j-1}+1)^m/M=r^{-1+o(1)}$ on the growing schedule, with $M=\prod_i |F_i|$.

The rank test uses the core rows retained by the selector. A computation on the full raw fiber alone can overestimate their modular rank.

The residual key can also be found directly from the core normal. Obtain the earlier unit pivots by taking the earliest attainable later-slot completion at their required group totals. Extend $u$ as above. Then $w$ is the first raw row whose integer evaluation on $u$ is nonzero. Every earlier raw row is spanned by earlier selected rows in $D$. To locate that key, store the minimum and maximum attainable evaluations for each suffix and each group residue. Each slot updates these extrema by adding its label's signed score and taking the extrema over labels. From the first slot onward, take the earliest label for which the required remaining residue is reachable and at least one extremum leaves a nonzero final score. This takes $O(r\sum_i |F_i|)$ integer operations and $O(mr)$ stored extrema once the extended normal is known. The verifier independently recovers the residual key and its signed evaluation on every census hole this way.

## When an odd suffix forces eta to equal one

At an odd critical suffix let $A$ be the normalized boundary block, $A'=A\setminus\{0\}$, $S$ the predecessor support, and $H=G\setminus S$. Under the equal-rank hypothesis above, if $P\in A'+A'+S$, then **the first native row in the doubled-boundary cylinder with two nonreference boundary labels fills the rational and modular core simultaneously**. Consequently $\eta=1$.

Indeed, all earlier rows in that cylinder with one nonreference are swaps of rows from the core. A row with zero nonreferences at $P$ is impossible. The first count-two row evaluates to $-P\ne0\pmod r$ on the core score $s$. Any integral row in the rational span of the selected core reduces into its modular span, since the core has a maximal minor invertible modulo $r$. Thus the count-two row must be selected. All active coordinates now have full rank in both fields. The remaining earlier-block pivots have unit diagonal.

This holds at **every** such defect-one, equal-rank hole when $|H|<|A'+A'|$. Otherwise a hole with no count-two row would satisfy $P-A'-A'\subseteq H$. Let $L=\max_{v\ne0}|A\cap(A+v)|$. The additive energy of $A'$ is at most $(1+L)|A'|^2$, by counting differences with zero handled separately. Cauchy-Schwarz gives $|A'+A'|\ge |A'|^2/(1+L)$. The affine quartic bound in `shortest_suffix_rank.txt` gives $L=O(q^{1/4}(\log q)^{11})$ for the genuine growing masks, whose sizes are comparable to $q$. In particular $|H|=o(q^{7/4}/(\log q)^{11})$ suffices. Together with the full-rank completion theorem, this identifies two opposite outcomes in the same small-hole regime.

## A sufficient height bound for eta to vanish

Drop the equal-rank hypothesis. The modular vector

$$
v=\beta s-P\delta u
$$

annihilates every selected row by the two evaluation identities above. If $r\nmid\beta$, then on every deeper block its score is $\beta k x-P\delta u_i(x)$. Write $V_i$ for the set of reduced values of $u_i$ on that block, including its reference. If $\delta=0\pmod r$ the score is injective there. Otherwise, among $b$ labels with one common score, each ordered pair of distinct labels gives a nonzero scalar difference in a fixed multiple of $V_i-V_i$. Each such difference occurs at most $L_i=\max_{d\ne0}|F_i\cap(F_i+d)|$ times. Therefore

$$
b(b-1)\le L_i\, |(V_i-V_i)\setminus\{0\}|.
$$

Equal quotient classes have equal scores. This estimate can be used on just one block or multiplied over deeper blocks, capping each factor at one.

In particular, suppose that **all active entries of the primitive integer normal** have absolute value $\le B=q^{7/4-\epsilon}$, for fixed $0<\epsilon<7/4$. Then the unchanged selector satisfies

$$
\eta\le r^{-\epsilon/4+o(1)}.
$$

To see this, the sum of blockwise maxima of $|u_i|$ starts at most $mB$. Each earlier unit pivot uses at most two labels per later block, so assigning the next block multiplies that sum by at most three. Any residual row has at most four signed occurrences per block. Thus $0<|\beta|\le4\cdot3^{j-1}mB<r$ eventually. Each $V_i-V_i$ has at most $4B+1$ elements. The genuine bound $L_i=O(q^{1/4}(\log q)^{11})$ now gives a mode fraction at most $q^{-\epsilon/2+o(1)}$ in each deeper block. There are at least $\lfloor m/2\rfloor$ such blocks and $q^m=(16+o(1))r$. This establishes the exponent without a full-rank tail or knowledge of the residual row. A deficit-one hole with this normal-height bound on an infinite prescribed family is still required.

## Exact checks

The reproducible census uses 45 distinct scaled inputs listed in `one_pivot.py`. These inputs were selected from the archived small-curve search for a critical suffix of at least three slots, terminal potential at most $373/336$, and at least one deficit-one hole. The verifier regenerates the seed decisions at the scaled widths, checks every deficit-one hole on the listed inputs, decodes the native selected keys, and computes the completed modular quotient. The counts summarize these finite inputs.

| Suffix | Deficit-one holes | Selected core keeps its rank mod r | Eta equals one |
|---|---:|---:|---:|
| Odd | 43 | 41 | 41 |
| Even | 14 | 14 | 13 |

All 41 odd equal-rank cases have a count-two row. In 19 of them, no scalar dilation fits the doubled deeper blocks in a common total interval of width less than $r$. Thus eliminating the short-interval obstruction from `single_hole_profiles.txt` still allows $\eta=1$. On the seven-block control over $\mathbb F_{73}$, shift 56 has residual key 23,151, $\beta=-53$ for the verifier's choice of sign, and $\delta=-1$.

The even exception is $y^2=x^3+17x+12$ over $\mathbb F_{23}$, $r=31,m=4,P=(15,10)$, shift 20 relative to $(0,9)$. Its residual key 950 has $|\beta|=31$, $\delta=0$, and the completed $\eta=1/720=1/M$. An odd positive example on $y^2=x^3+17x+11$ over the same field has $r=17,m=3$ and shift 12. Its selected core loses one further rank modulo 17, $|\beta|=3$, $\delta=-1$, and $\eta=1/56$.

For the two saved genuine two-block seeds we also ruled out the short-interval obstruction independently of row elimination. For each nonzero dilation up to sign, sort the first 32 native labels of the deep block modulo $r$. Their minimum containing arc width is $r$ minus the largest cyclic gap. The minimum over all dilations is 2,371,285 at order 4,194,403 and 2,717,738 at order 5,000,011. Each exceeds $r/2$ already on the 32-label subset. Consequently the entire doubled deep block cannot satisfy the width hypothesis at either order. These computations use the genuine saved masks at $m=2$.

From this directory run `python -B one_pivot.py` with NumPy and python-flint.
