# A finite obstruction to combining the two digits

In [Zhang's carry example](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/carried-shells.md), an existing table for two independent residues fails after one feeds into the next. Could a different table of the same length fix it? The following calculation rules that out at radix five for three or more carried pairs, even if **all** the weights are chosen afresh over the rationals.

## Setup

For one carried pair let $x=r+2s$, $y=u+2v$ with four integer variables. Define the formal series

$$
 V_z(T)=\sum_{x+5y\equiv z\bmod 25} T^{r^2+s^2+u^2+v^2}.
$$

With $h$ pairs the requested common shell weights are $c_0,\ldots,c_m$ satisfying

$$
 \sum_{j=0}^m c_j[T^j]\prod_{i=1}^h V_{z_i}(T)=1
 \qquad\text{for all } z_i\in\mathbb Z/25.
$$

For comparison, applying [the independent-digit bound](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex) to $2h$ separate labels modulo five gives a last index $\lfloor 2h\cdot20^2/12\rfloor$. This is 200 for three pairs.

## A rank certificate

Take $h=3$. The symmetry $V_z=V_{-z}$ leaves representatives $0,\ldots,12$. Use the 455 triples with repetition in lexicographic order, each in nondecreasing order. Form the integer matrix with row

$$
 \big([T^j] V_aV_bV_c\big)_{j=0}^{360}
 \quad\text{followed by }1.
$$

Keep the first independent rows modulo 1,000,003, in order. The last selected row is row 452, counting from one. The resulting 362 by 362 minor has determinant **447206 modulo 1,000,003**. [The certificate script](check_carry.py) checks primality, constructs the entries by convolving four-variable counts, then verifies every pivot and the determinant. The [transcript](evidence/carry.txt) is included. All coefficients needed are finite counts within radius $\lfloor\sqrt{360}\rfloor$ on each axis.

The minor has nonzero integer determinant. Consequently no rational linear combination of the coefficient columns through 360 gives the last column. This proof works regardless of possible denominators in a rational solution. In particular $m\ge361$ for three pairs.

For general $h$ this gives
$$
 m\ge361\lfloor h/3\rfloor .
$$
Indeed, the full rank over the rationals provides a rational combination of triple products whose first 361 coefficients vanish and whose combining coefficients sum to one. Raise this combination to the power $\lfloor h/3\rfloor$ and multiply by $V_0^{h\bmod3}$. Its coefficients still combine with mass one and its order of vanishing is at least the displayed bound. Any shorter table would send it to both zero and one. For $h\ge3$ this exceeds the independent-digit prefix, since writing $h=3a+b$ gives $200h/3\le200a+400/3<361a$.

The original independent table remains valid for the independent problem. This is a fixed-radix obstruction to one proposed merge. It neither identifies the optimal length nor gives a growing-radix lower bound, and it permits no conclusion about nonradial rules.
