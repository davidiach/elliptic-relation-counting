# A lower bound for universal recovery from ordinate branches

This note concerns the affine deformation and linear projection of [Zhang, §5](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex). It uses the [ordinary net determinant in §3](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex). The lower bound applies to rules recovering the projected **series** by linear combinations of whole branch evaluations. It allows arbitrary series coefficients in the rule. It leaves open algorithms exploiting the particular search formula or computing only the final scalar.

## Statement

Work in odd characteristic. Take $s\ge5$ admissible columns with distinct abscissas, any allowed nodal parameters, and $K\ge2s$. Let $R=k[S]/(S^{K+1})$. For brevity put $X_i=x_i(S)$ and $L_i=a_1(S)X_i+a_3(S)$. Let

$$
 A=R[Y_1,\ldots,Y_s]/(Y_i^2+L_iY_i-N_i)_{1\le i\le s},
 \qquad N_i=X_i^3+a_2(S)X_i^2+a_4(S)X_i+a_6(S).
$$

Write $P:A\to R$ for the $R$-linear map replacing each squarefree $Y_I$ by the corresponding product of input ordinates $y_I$ after reduction in this basis. For each sign vector $\epsilon$, let $E_\epsilon$ substitute the corresponding formal branches $Y_i^{\epsilon_i}$ at the node. Assume a fixed set of coefficients $c_\epsilon\in R$ gives

$$
 P(F)=\sum_{\epsilon}c_\epsilon E_\epsilon(F)
$$

for every product $F$ of at most three ordinary nets with indices in $\{-1,0,1\}^s$. Then at least $2^{s-7}$ coefficients are nonzero. For $a_2=0$ the bound improves to $2^{s-5}$. If also $a_6\ne 1$, all $2^s$ coefficients are nonzero. If neither nodal ordinate equals $y_i$ at any column, all $2^s$ coefficients are units.

Allowing a repeated anchor index gives the same odd-characteristic conclusion with at most **two** nets of norm at most $2s$. In characteristic two, the corresponding single-net test needs at least $2^{s-7}$ nonzero coefficients. The precise hypotheses for these variants are below.

These tests lie within the degree and factor-count envelope of the normal forms in [§4](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex). One can set the squared radius to zero, use constant indices of norm at most $2s$, and pad with $W_{e_1}=1$. A common clearing factor $D(S)^{e_0}$ is a unit. The tests need not occur as terms of any single search.

## Why three factors suffice

Let $J$ have size $j$ with $1\le j\le\lfloor(s-1)/2\rfloor$. Choose a disjoint filler set $B$ of $j+1$ columns. On $J\cup B$ assign signs $\sigma_i=\pm1$, using zero outside. Write $Y_i(+) = Y_i$ and $Y_i(-)=-L_i-Y_i$. By the ordinary net determinant formula with every multiplicity one, $W_\sigma$ times a unit in $R$ is the determinant with row $i$ given by

$$
 (1,X_i,\ldots,X_i^j,\;Y_i(\sigma_i), X_iY_i(\sigma_i),\ldots,X_i^{j-1}Y_i(\sigma_i)).
$$

Indeed the signs and factors $X_i-X_l$ in that formula depend only on $\sigma$ and the abscissas. All the differences are units because the nodal abscissas are distinct.

Sum these determinants over signs with weight $\prod_{i\in J}\sigma_i$. By multilinearity this takes the row difference on $J$ and row sum on $B$. Each row in $J$ now vanishes in the first $j+1$ columns. Up to an overall sign, the determinant is

$$
 2^{j+1}\,\Delta(X_B)\Delta(X_J)\prod_{i\in J}(2Y_i+L_i),
$$

where $\Delta$ denotes the Vandermonde product. Thus every such product of $2Y_i+L_i$ lies in the span of single nets. Because $3\lfloor(s-1)/2\rfloor\ge s$ for $s\ge5$, split any subset into at most three blocks of this size. Fillers can be reused between blocks. Multiplying the expansions shows that the tested products span every squarefree product of $2Y_i+L_i$. These products are a basis of $A$ because $2$ is invertible. Therefore the proposed rule must hold on all of $A$.

## Exact support of the projection

Each pair of roots differs by a unit. The Chinese remainder theorem identifies $A$ with $R^{2^s}$ by the branch evaluations. The idempotent supported at one branch is

$$
 e_\epsilon = \prod_i
 \frac{Y_i-Y_i^{-\epsilon_i}}{Y_i^{\epsilon_i}-Y_i^{-\epsilon_i}}.
$$

Applying the rule to this idempotent forces $c_\epsilon=P(e_\epsilon)$, the displayed product with every $Y_i$ in the numerator replaced by $y_i$. Hence a branch cannot be dropped whenever its projected idempotent survives truncation.

To bound the surviving support for arbitrary allowed nodal choices, let $\beta_i=x_i-\xi_i$ and consider the polynomial before truncation

$$
 F_i(S)=y_i^2+L_i y_i-N_i=(y_i-Y_i^+)(y_i-Y_i^-).
$$

It has degree at most three and vanishes at $S=1$. If it is nonzero, its order at zero is at most two. Thus either choice of numerator at that column has order at most two. If it vanishes identically, one numerator is identically zero and the other is a unit. In particular $K\ge2s$ suffices for every product of nonzero choices to survive. Exactly $2^{s-e}$ branches survive when $e$ columns have $F_i\equiv0$.

For an exceptional column the coefficient of $S^3$ is $-\beta_i^2(\beta_i+a_2)=0$, so $\beta_i\in\{0,-a_2\}$. At $S=0$ the input point $(x_i,y_i)$ lies on the translated nodal cubic

$$
 y^2+(x-\beta_i)y=(x-\beta_i)^3 .
$$

For $\beta_i=0$, the coefficient of $S^2$ forces $a_6=1$. The coefficient of $S$ gives
$$
 ((a_1-1)\xi_i+a_3)y_i-a_2\xi_i^2-a_4\xi_i-1=0.
$$
Since $\xi_i\ne0$, put $z_i=y_i/\xi_i$. The nodal equation gives $\xi_i=z_i^2+z_i$ and $y_i=z_i(z_i^2+z_i)$. Substituting these into the displayed equation yields a polynomial in $z_i$ of degree at most five with constant term $-1$. Distinct nodal abscissas give distinct $z_i$. Thus there are at most five such columns, and none when $a_6\ne1$.

For $\beta=\beta_i=-a_2\ne0$, writing $\alpha=a_1-1$, the coefficients of $S^2$ and $S$ in $F_i$ give

$$
 \alpha y_i=\beta\xi_i+a_4+(a_6-1)/\beta,
 \qquad
 (\alpha\xi_i+\beta+a_3)y_i=2\beta\xi_i^2+a_4\xi_i+1.
$$

If $\alpha=0$, the first equation fixes $\xi_i$. Otherwise substituting the first equation into the second gives a quadratic in $\xi_i$ with nonzero leading coefficient $-\beta$ after moving the right side to the left. Hence there are at most two such columns. Distinct nodal abscissas are used here. Together the two cases give $e\le7$. The exceptional-column argument itself works in any characteristic.

**Sharp example for the affine family.** Over $\mathbb F_{23}$ take $(a_1,a_2,a_3,a_4,a_6)=(4,7,11,9,1)$, with discriminant $16$. Take the following triples $(\xi_i,y_i,\beta_i)$, in order,

$$
 (3,19,-7),\ (12,13,0),\ (10,12,0),\ (6,12,-7),
 (7,12,0),\ (18,19,0),\ (2,19,0).
$$

The parameters $u_i=y_i/(\xi_i+y_i)$ are $4,18,11,16,20,3,2$. The input abscissas $x_i=\xi_i+\beta_i$ are $19,12,10,22,7,18,2$. The input $2y_i+a_1 x_i+a_3$ values are $10,16,6,8,17,6,11$. Direct substitution gives $F_i\equiv0$ in every column. This example concerns admissible point lists in the deformation, without requiring that a particular search construct this list.

## Two nets by repeating an anchor

Keep the same projection, now in any characteristic with $s\ge2$ and $K\ge2s$. Choose one anchor column $a$. For each subset $J$ of the other columns, let $j=|J|$ and take $V_J=W_{(j+1)e_a+\sum_{i\in J}e_i}$. Its index has norm $2j+1$. The confluent determinant formula of §3 gives a determinant with the same $2j+1$ function columns as before, $j+1$ rows for the Hasse jet of the anchor and one row per member of $J$. Its prefactor is a unit in the anchor algebra $B=R[Y_a]/(Y_a^2+L_aY_a-N_a)$. Indeed all abscissa differences are units, and $2Y_a+L_a$ is a unit on both branches. The jet entries belong to $B$ by implicit expansion with this invertible derivative.

Expand $V_J$ in squarefree products of the non-anchor ordinates, over $B$. The coefficient of $\prod_{i\in J}Y_i$ is a unit. To get that monomial the rows of $J$ must use all $j$ columns involving $y$. Their coefficient determinant is a Vandermonde on $X_J$. The anchor rows then use the columns $1,x,\ldots,x^j$, whose jet matrix has entries $[w^h](X_a+w)^l$ for $0\le h,l\le j$ and determinant one. All other terms use proper subsets of $J$. Thus the $V_J$ form a triangular basis of $A$ over $B$.

In odd characteristic $1,W_{2e_a}=2Y_a+L_a$ span $B$ over $R$. The test family $V_J,W_{2e_a}V_J$ spans all of $A$, so its fixed linear rule has exactly the same support bound as above. Each individual index has norm at most $2s$.

## Characteristic two

Suppose now that the characteristic is two and the rule is required on just the single nets $V_J$. They are invariant under simultaneous inversion $Y_i\mapsto Y_i+L_i$. In the determinant each column $yx^l$ gains a combination of $x^l$ and $x^{l+1}$, including on the jet rows. The prefactor is unchanged since $2Y_a+L_a=L_a$. Restrict the anchor to its positive branch. Each orbit of sign patterns under simultaneous sign reversal has exactly one such representative, and the same triangular argument gives a basis on these representatives. Consequently the single nets span the invariant subalgebra over $R$.

Write $w_\epsilon=P(e_\epsilon)$ for the full coefficients. Applying the rule to the invariant idempotent $e_\epsilon+e_{-\epsilon}$ forces the **sum** of its two coefficients to equal $w_\epsilon+w_{-\epsilon}$. If $e\ge1$, the $2^{s-e}$ nonzero full coefficients occur in different orbits, proving a lower bound of $2^{s-e}$.

If $e=0$, hold the anchor sign positive and choose a different coordinate $i$. Fix the signs on all other coordinates. Let $A_0,B_0$ denote the two products of Lagrange factors on those other coordinates, for the fixed pattern and its reversal respectively. Both products are nonzero by the order bound. Let $a_0,b_0$ be the two local Lagrange factors at $i$, so $a_0+b_0=1$. The two orbit sums for the two choices at $i$ are

$$
 a_0A_0+b_0B_0,\qquad b_0A_0+a_0B_0.
$$

The matrix has determinant $(a_0+b_0)^2=1$ in characteristic two. At least one of these sums is nonzero for each of $2^{s-2}$ choices of the other non-anchor signs. Combining both cases gives at least $2^{s-7}$ nonzero coefficients in every characteristic for the corresponding repeated-index test family.

## Consequence for the one-third target

Put $U=n^{1/3}(\log_2 n)^{2/3}$. Suppose a search covers $2^{\Omega(n)}$ distinct scalar candidates by $2^{O(U)}$ lists, each described by at most $s$ integer coordinates with $2^{O(U)}$ possibilities each. Counting the union forces $s=\Omega(n/U)$. When the search uses at least one independently deformed column per such coordinate, the universal projection above needs $2^{\Omega(n/U)}$ branches, exceeding $2^{O(U)}$. This argument assumes coverage, bounded coordinate ranges and separate branch probes. The bound also applies to adaptive exact black-box queries on the full algebra by comparing the zero input with an unqueried idempotent on its query path.

The result gives no lower bound for the discrete logarithm problem, for correlated deformations, for a projection chosen separately for each integrand, or for direct recovery at $S=1$. Substitution at $S=1$ is not even a well-defined operation on $R$ without choosing a representative. Zhang uses a degree bound on a recovered polynomial for that final step.
