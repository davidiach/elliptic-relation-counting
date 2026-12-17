# The sharp loss for Zhang’s mixed product distribution

Use natural logs and the product law of [Zhang, Four-sevenths, §§1–5](https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/four-sevenths.md). Write $L=\log P$, $l=\log L$, $kW=L-\log 2$, $Y=e^W$. Assume $W\asymp L^\omega l^{1-\omega}$ for fixed $4/7\le\omega\le7/8$, $\sqrt k=o(j)$ and $j\le 2k/5$. The product $h$ is twice the product of $a=k-j$ independent prime draws in $[Y/e,eY]$ and $j$ independent uniform integer draws in $(N,2N]$ with $N\asymp Y$, $2N\le eY$. The probability of any prime on one draw is $O(W/Y)$.

Let $C_x$ count the distinct retained products in $x+1<h<x+1+\sqrt x/2$. Define
$$
 M=\log W-\log\log j,\qquad
 R_*=a\log(kW)+jM\log j,\qquad E=k+j\log j.
$$

**Claim.** When Zhang’s pre-deletion comparison (10) and the density bound in his §1 hold, every deletion of tuples of total probability at most $L^{-60}$ satisfies
$$
 C_x\ge\sqrt P\exp(-R_*-O(E))
$$
for all but $O(PL^{-40})$ integer centers in $[P,2P]$. Conversely, there exists a deletion of probability at most $L^{-60}$ for which
$$
 C_x\le\sqrt P\exp(-R_*+O(E))
$$
outside $O(PL^{-40})$ centers. The converse needs no Fourier estimates. Both conclusions also hold with $O(P^{1/d} L^{-40})$ exceptional centers of the form $p^d$ for $d=1,2$ and $p$ prime.

In particular, at Zhang’s endpoint $W\sim C L^{4/7}l^{3/7}$, $j=\lfloor k/4\rfloor$, the sharp robust loss is
$$
 R_*=\frac{3}{49}k(l-\log l)^2+O(kl).
$$
Indeed $\log j=(3/7)(l-\log l)+O(1)$ and $M=(4/7)(l-\log l)+O(1)$. The extra logarithm compared to a loss of order $kl$ is forced for this sampling law with adversarial deletions. The conclusion imposes no obstruction on unrestricted smooth numbers or on a different sampling law.

## Concentration of prime divisors

For one integer draw $D$ write $v_p(D)$ for the exponent of $p$ and define
$$
 X(D)=\sum_{j<p<Y/e}v_p(D),\qquad V(D)=\sum_{p\le j}v_p(D)\log p .
$$
For any positive integer $d$, $\Pr(d\mid D)=1/d+O(1/N)\le 2/d$ where the upper bound follows directly by counting multiples up to $2N$. Summing first powers by the prime reciprocal sum, and bounding all higher powers by $\sum_{p}\sum_{b\ge2}2/p^b=O(1)$, gives $\mathbb E X=M+O(1)$. The accumulated floor error on first powers is $O(Y/N)=O(1)$.

For any finite prime set and $1\le z_p<p$, expansion in nonnegative divisibility indicators gives
$$
 \mathbb E\prod_p z_p^{v_p(D)}
 \le 2\prod_p\left(1+\frac{z_p-1}{p-z_p}\right).
$$
Indeed the coefficient at $1_{p^b\mid D}$ for $b\ge1$ is $z_p^b-z_p^{b-1}$. On the interval $j<p<Y/e$ take $z_p=e^{1/l}$ to get $\mathbb E e^{X/l}=O(1)$. On $p\le j$ take $z_p=p^{1/\log j}$ to get $\mathbb E e^{V/\log j}=O(1)$, using $p-z_p\gg p$ for sufficiently large $j$, $z_p-1\ll\log p/\log j$ and $\sum_{p\le j}(\log p)/p=O(\log j)$.

Put $s=l^{-2}$. The Taylor remainder bound $|e^u-1-u|\le u^2 e^{|u|}/2$ and $X^2e^{sX}\ll l^2 e^{X/l}$ yield
$$
 \log\mathbb E e^{\pm s X}\le \pm s M+O(s).
$$
Independence and Markov’s inequality now show that outside a set of probability $O(e^{-c j/l^2})$ we have simultaneously
$$
 \left|\sum_{i=1}^j X(D_i)-jM\right|\le C_0j,\qquad
 \sum_{i=1}^j V(D_i)\le C_0 j\log j
$$
for a sufficiently large constant $C_0$. Here and below $D_i$ index only the integer draws. Since $j\ge \sqrt k$ eventually, this exceptional probability is $o(L^{-100})$.

## Maximum mass after trimming

Discard the exceptional tuples. For an integer $h\le3P$, the $a$ ordered prime slots can be assigned in at most $(2k)^a$ ways because $h/2$ has at most $\log(3P)/(W-1)\le 2k$ prime factors at least $Y/e$, counting multiplicity. Fix such an assignment and let $m$ be its remaining product. If an assignment of the retained integer slots exists, the bounds on total $X$ and $V$ hold for $m$ by additivity.

There are at most $\tau_j(m)=\prod_{p^b\parallel m}\binom{j+b-1}{b}$ assignments of these slots. At $p\le j$ bound the binomial coefficient by $p^b(1-1/p)^{-j}$ using the generating series. The log cost of all these primes is at most $V(m)+O(j\log\log j)=O(j\log j)$. At $p>j$ use $j^b$. There are at most $j$ prime factors at least $Y/e$ in $m$ because each integer slot is at most $eY$. These two estimates give
$$
 \log\tau_j(m)\le jM\log j+O(j\log j).
$$
Each original tuple weighs at most $P^{-1}W^a e^{O(k)}$. Thus the remaining mass of a single product is at most $P^{-1}\exp(R_*+O(E))$. Any further allowed deletion only decreases this quantity. Inserting this bound in Zhang’s §5 gives the first assertion. In detail the smoothing loses $O(L^{-60})$ in integral, so comparison (10) and the continuous density bound give a value $\gg k^{-1/2}$ at a suitable point for each nonexceptional center. The kernel is bounded by $O(\sqrt P)$, so dividing by the single-product bound costs an additional $O(\log k)$ in the exponent, absorbed by $O(E)$.

## A deletion giving the converse

Delete precisely the exceptional tuples from the concentration step. Every remaining product has at least $a$ prime factors in $Q=[Y/e,eY]$ and at least $jM-C_0j$ prime factors in $S=(j,Y/e)$, counting multiplicity. Choose weights $z_p=kW$ on $Q$ and $z_p=j/2$ on $S$. They are at most $p/2$ for all sufficiently large $P$. The same nonnegative expansion, now summed over integers $n\le3P$, gives
$$
 \sum_{n\le 3P}\prod_{p\in Q\cup S} z_p^{v_p(n)}
 \le 3P\prod_{p\in Q\cup S}\left(1+\frac{z_p-1}{p-z_p}\right)
 \le 3P\exp(O(k+jM)).
$$
The last step uses $\sum_{p\in Q}1/p=O(1/W)$ by the prime counting bound and $\sum_{p\in S}1/p=M+O(1)$. Since $M=O(\log j)$, the weight of each retained product is at least $\exp(R_*-O(E))$. Hence there are at most $P\exp(-R_*+O(E))$ such products up to $3P$.

Each product occurs for $O(\sqrt P)$ integer centers and $O(1)$ square centers. Sum the incidence counts and apply Markov’s inequality with a factor $L^{40}$ over the respective natural scales $P$ and $\sqrt P$. Its log cost is absorbed by $O(E)$, proving the converse.
