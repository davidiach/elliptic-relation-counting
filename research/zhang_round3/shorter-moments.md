# Reducing the one-third coefficient to 1.93

The second row of [the auxiliary estimate](spread-auxiliary.md) admits the substitutions
$$
      D=193/100,\qquad b_*=708/100000.
$$
Keep $\tau=0.501$, $R=2.2$, $g=0.143$, $v=z^4$ and $j=k-\lfloor k/z\rfloor$. This improves the time coefficient at the **same cap** $b_0$ with the coverage estimates of [the saddle-point argument](saddle-count.md). This is a written refinement, using [Ford's paper](https://arxiv.org/abs/1910.08209) on Vinogradov's integral. The intermediate recurrence matters because both moment orders below are smaller than the range stated in Ford's Theorem 3.

## 1. Stopping the iteration earlier

Let $d$ be a large positive integer, $a=\lceil \rho d\rceil$, $u=ad$ and $D_d=d(d+1)/2$. For the full moment of degree $d$ on the first $M$ integers,
$$
 \log J_{u,d}(M)\le(2u-D_d+\epsilon_\rho d^2)\log M+O(d^3\log d).          \tag{1}
$$
Use $(\rho,\epsilon_\rho)=(31/20,0.028)$ or $(13/10,0.046)$. Here and below the notation $d,a,u$ is local. For (1) use [Ford, Lemma 3.5 and the proof of Lemma 3.6, pp. 22–27](https://arxiv.org/pdf/1910.08209#page=22) with degree $d$ in place of his $k$. The number of iterations is the parameter $n$ there. We give the range check explicitly.

Start with $\Delta_1=d(d-1)/2$. At step $i$ use $r_i=\lfloor d-\Delta_i/d+1\rfloor$ while $\Delta_i>d$. Ford checks (3.11) for this choice in the proof of Lemma 3.6 under (3.13), precisely the preceding condition. Use the resulting recurrence for at most $a-1$ updates. This is within the $n\le d^2$ range of Lemma 3.5. If $\Delta_i\le d$ at some $i\le a$, extend that estimate trivially by
$$
 J_{ad,d}(M)\le M^{2(a-i)d}J_{id,d}(M).
$$
This follows by bounding the absolute value of the underlying exponential sum by $M$. The defect $d$ suffices for (1).

Otherwise put $\delta_i=\Delta_i/d^2$. The step and iteration estimates (3.14), (3.18) and (3.19) need only $\delta_{i-1}>1/d$ at each update. In particular (3.19) at $a$ gives
$$
 \delta_a\le
 \frac{\delta_1(2-\delta_1)e^{\delta_1}}{(2-\delta_a)e^{\delta_a}}
 \exp\big(-(a-1)(\beta+0.4\beta^2)+1.34/d\big),
 \qquad \beta=2/d-32/(21d^2).
$$
For clarity, the step preceding (3.19) sums the change of
$x+\log x+\log(2-x)$ from $i=1$ through $a$. Its error is bounded by $O(d^{-3})\sum_{i<a}1/\delta_i=O(d^{-1})$ via (3.18), since the ratio bound is $1-\Omega(1/d)$ and $\delta_{a-1}>1/d$. Thus the asymptotic conclusion does not need the specific constant 1.34. The denominator is at least two for $0\le\delta_a\le1/2$. Consequently
$$
 \delta_a\le (3/8)e^{1/2-2\rho}+o(1)<\epsilon_\rho
$$
for large $d$. The strict inequality follows even by replacing $e^{2\rho-1/2}$ by its Taylor sum through degree eight.

For the constants of Lemma 3.5 take the fixed $\omega=0.06$ used by Ford after (3.19), so $\eta=1.06$ and $\log V=O(\log d)$ in that lemma. Its recurrence takes the maximum of two factors at each step. The logs of the first factors sum to $O(d^3\log d)$ by $a=O(d)$. The logs of the second factors sum to $(d+1)(\Delta_1-\Delta_a)\log V=O(d^3\log d)$ by telescoping, stopping at $i$ if the earlier exit was used. The defects are decreasing during these steps by (3.14). The log of each maximum is bounded by the sum of the two logs. This proves (1) without extending the statement of Theorem 3 to other parameters.

## 2. Two distinct degrees

Use $A=\log P$, $z=\log A$, $w$ and the integer draw of [the second row](spread-auxiliary.md). Denote its unconditioned interval by $(N,2N]$ and write $W'=\log N=w+O(1)$. For $N\le |t|\le P^\tau$ take $\lambda=\log|t|/W'$. The range $1\le\lambda\le z$ follows from Ford's Theorem 2 as in [the original estimate](../zhang_next/endpoint-constant.md). For $\lambda>z$ put
$$
 \delta=2,\qquad \gamma=7/4,\qquad
 d=\lceil\delta\lambda\rceil,\quad e=\lceil\gamma\lambda\rceil,\quad
 M=\lfloor N^{1/4}\rfloor,\quad
 r=d\lceil 31d/20\rceil,\quad s=e\lceil 13e/10\rceil.
$$
Here $r,s$ denote only the two local moment orders. Use [Ford, Lemma 5.1](https://arxiv.org/pdf/1910.08209#page=42) with his $(k,g,h)=(d,e,1)$, both shift lengths $M$, and the full second set. The lemma allows $1\le h\le g\le k$. Choosing the smaller degree $e$ discards a narrow part of the saving but reduces both the moment defect and the root taken at the end. The normalized additive errors sum to at most $3N^{-1/2}$ by $d\ge 2\lambda$. The last normalized term, raised to $2rs$, is bounded by
$$
 (5r)^d M^{-2r-2s+D_d} J_{r,d}(M)J_{s,e}(M)\prod_{i=1}^e U_i,
$$
where
$$
 U_i=\min\left(2sM^i,2s/r+2+\frac{s|t|M^i}{\pi i N^i}
              +\frac{4\pi i(2N)^i}{r|t|M^i}\right).
$$
Here $i$ is an integer. Conjugate negative frequencies and take a zero additive shift by continuity. Applying (1) at both degrees leaves the power $M^{-D_e+0.028d^2+0.046e^2}$ before the product, apart from $\exp(O(d^3\log d))$. Thus the factors to estimate are precisely $U_i/M^i$.

For $\lambda\le i\le\gamma\lambda$, this ratio saves the exponent $\min(i/4,i-\lambda,\lambda-i/2)$ of $N$, up to a factor $\exp(O(d+\log d))$. Outside this range use $2s$. Flooring $M$ changes the logarithm by $O(d/M)$ per factor. The sum of the saved exponents is $\lambda^2 I+O(\lambda)$ with
$$
 I=\int_1^{7/4}\min(x/4,x-1,1-x/2)\,dx
   =\frac16-\frac1{64}.
$$
The three lines meet at $4/3$. The full triangle to $2$ has area $1/6$ and the part beyond $7/4$ has area $1/64$. All $O(d^3\log d)$ errors are $o(\lambda^2 W')$ uniformly since $A\log A/w^2=o(1)$.

Taking the root and using $\lambda\le\tau A/W'$ gives a saving in the exponential of at least
$$
 \left(\frac{I-(0.028\delta^2+0.046\gamma^2)/4}
              {2(31/20)(13/10)\delta^2\gamma^2\tau^2}-o(1)\right)\frac{w^3}{A^2}.
$$
The fraction exceeds $0.007087$. The additive errors above and the $O(A^{-400})$ perturbation from restricting each draw are $o(w^3/A^2)$. Since $w^3/A^2=o(1)$ uniformly, the claimed bound with $b_*=0.00708$ follows for large $A$.

## 3. Final comparison

The prime-sum estimate does not change. At the new cutoff the coefficient of $H$ in the log-measure bound and the limiting coefficient of the integer suppression satisfy
$$
 gR(7/12)^{3/2}D^{-3/2}<0.0523
   < 2b_*D^2 =0.052744584 .
$$
All the other margins in the second row only require $D$ fixed and greater than one. The auxiliary and outer transfers, block test and saddle count now apply with $D=1.93$. In particular [changing the cap](saddle-count.md) by the factor $8$ gives time coefficient below $6.34$ and leading log-loss coefficient $5/96$ on the original scales. That comparison uses a different cap and therefore a different accepted family.

[Spread.lean](Spread.lean) checks the rational margins, including the Taylor lower bounds. The analytic recurrence remains a written argument.
