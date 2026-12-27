# Proof notes for BH-029 and BH-030

These notes recover the analytic proof from the reviewed V7 work. The common construction, character criterion, projective four-point lemma, and moment lemmas are given in [proofs/thresholds.tex](proofs/thresholds.tex) and [proofs/character-map.tex](proofs/character-map.tex). We use their exact definitions below; these notes do not replace the original files.

## 1. Common criterion and estimates

Choose $h$ independently selected ordered qualifying row quadruples of projective directions in $\mathbb P^1(\mathbb F_q)$, with independent random scalar signs, and let $W$ be a real Hadamard matrix of order $h$. A qualifying quadruple is arbitrary for $q\equiv3\bmod4$; for $q\equiv1\bmod4$, the three quadratic-character products of the three pairings of its directions are not all equal. For a column $j$ of $W$, write $N_j$ for the number of column directions whose cross-signs match that column, each sign repeated four times, modulo whole-column reversal. A direction coinciding with a row direction is not allowed.

The projective moment lemma in the existing proof gives
$$a_0=\frac{q-3}{q+1},\qquad \mu=\mathbb EN_j=(q+1)a_0^h2^{1-4h},\qquad \mathrm{Var}(N_j)\le\mu.$$
By Bernoulli's inequality, $\mu\ge(q+1-4h)2^{1-4h}$.

If $q\equiv1\bmod4$, let $Y_j$ count ordered bad $\ell$-tuples (every four-subset fails qualification) in column class $j$, and set
$$\alpha=1-\frac{q+1}{4(q-2)},\quad B_s=(s-3)2^{s-2}+1,\quad g_s=1+B_s/\sqrt q,\quad D_\ell=(\ell-1)(\ell-2)/2-1.$$
The existing bad-moment lemma bounds
$$\frac{\mathbb E Y_j}{\mu^\ell}\le a_0^{-h\ell}\alpha^{-h}2^{-D_\ell}\prod_{s=3}^{\ell-1}g_s\,g_\ell^{4h}. \tag{1}$$
If the column class has no qualifying quadruple with probability at least $1/h$, the same lemma gives, provided all factors are positive,
$$\frac{\mathbb E Y_j}{\mu^\ell}\ge\frac1h\prod_{i=0}^{\ell-1}\left(1-\sqrt{(h-1)/\mu}-i/\mu\right). \tag{2}$$
Briefly, the first estimate counts bad projective tuples by quadratic-character pattern enumeration, applies the character bound and conditions each random row group on qualification. For the second, condition on the bad event, use Cauchy–Schwarz with the variance bound for the conditional mean of $N_j$, and use convexity of the zero-extended falling factorial.

If each target class fails with probability strictly less than $1/h$, the union bound supplies a simultaneous set of qualifying column quadruples. Independent signs allow the cross-character matrix $W\otimes J_4$. Repeated row directions between groups, or column directions between distinct classes, would force two rows or two columns of $W$ to be proportional; cross coincidence is excluded by its zero determinant. Apply the qualifying-quadruple lemma to arrange a common determinant on each side, then the existing Walsh construction with $L=R=1$ yields $GH(16hq;EA(q))$. Nontrivial additive characters give the corresponding Butson matrix.

## 2. BH-029: uniform sufficient bound

Under the first proposed bound, $\mu\ge3h$; under the refined bound, $\mu\ge h+8\sqrt h$. For $q\equiv3\bmod4$ the bad event is $N_j\le3$. Both cases have $\mu>h+5$, so
$$(\mu-3)^2-(h-1)\mu=\mu(\mu-h-5)+9>0.$$
The one-sided Chebyshev bound using $\mathrm{Var}(N_j)\le\mu$ gives probability $<1/h$.

For $q\equiv1\bmod4$, both thresholds imply $q\ge h2^{4h-1}+4h$. For $4\le\ell\le h+1$, $\alpha\ge 5/7>2^{-1/2}$. By the monotonicity of $B_s$ and $\log(1+x)\le x$,
$$\log\!\left(a_0^{-h\ell}\prod_{s=3}^{\ell-1}g_sg_\ell^{4h}\right)
\le\frac{4h(h+1)}{q-3}+\frac{5h^2 2^{h-1}}{\sqrt q}
\le \frac{4(h+1)}{2^{4h-1}}+\frac{5h^{3/2}}{2^{h+1/2}}<\log2.$$
Indeed the first summand is below $1/16$, and the second is $5/16$ at $h=8$ and decreases thereafter. Thus (1) is strictly below $2^{1+h/2-D_\ell}$.

For the first bound choose $\ell=h+1$. Using $\mu\ge3h$, every factor in (2) exceeds $2/3-1/\sqrt3>1/12$. For admissible $h\ge12$ we have
$$2+h/2-h(h-1)/2+\log_2h+(h+1)\log_2 12<6+16h/3-h^2/2<0.$$
Consequently $1/(h12^{h+1})>2^{1+h/2-D_\ell}$. The sole smaller admissible order $h=8$ is covered by the exact rational comparison
$$\frac18\prod_{i=0}^8(1-541/1000-i/24)>2^{-22},\qquad (541/1000)^2>7/24.$$
This contradicts (1) whenever the bad event probability is at least $1/h$.

For the refined bound put $x=\sqrt h\ge8,\ \ell=\lfloor2x\rfloor$. Each factor in (2) is at least
$$1-(1+8/x)^{-1/2}-2/(x+8)\ge1/x.$$
For $t=8/x\in(0,1]$, the difference is bounded below by $t/[2(1+t)]-t/[4(1+t)]\ge t/8$. The resulting lower bound is $x^{-(2x+2)}$. In contrast (1) is bounded above by $2^{-3x^2/2+5x-1}$ since $D_\ell\ge(2x-2)(2x-3)/2-1$. The inequality $3x^2/2-5x>(2x+2)\log_2x$ holds at $x=8$ and remains strict because the derivative of the difference is positive (use $\log_2 x\le x/2$ and $1/\log2<2$). It again contradicts (2). The criterion in section 1 concludes.

## 3. BH-030: Parseval improvement

For a fixed ordered bad $\ell$-tuple, send its first direction to infinity, and let the others have distinct affine coordinates $c_1,\ldots,c_{\ell-1}$. For each $\epsilon\in\{1,-1\}^{\ell-1}$ the relative pattern class has size
$$C_\epsilon\le\frac{q}{2^{\ell-1}}(1+u_\epsilon),\quad
u_\epsilon=\frac1q\sum_{\varnothing\ne A\subseteq[\ell-1]}\prod_{i\in A}\epsilon_i\sum_{z\in\mathbb F_q}\prod_{i\in A}\chi(z-c_i).$$
The product indicator is nonnegative at zeros, so this is an upper bound. Single-character sums vanish; the remaining absolute sums are bounded by $(|A|-1)\sqrt q$. Orthogonality of sign-group characters gives
$$\mathbb E_\epsilon u_\epsilon=0,\quad |u_\epsilon|\le B_\ell/\sqrt q,\quad
\mathbb E_\epsilon u_\epsilon^2\le V_\ell/q,\quad
V_\ell=\sum_{j=2}^{\ell-1}{\ell-1\choose j}(j-1)^2.$$
With $M=B_\ell/\sqrt q$, bound each moment of order $j\ge2$ above by $M^{j-2}\mathbb E u_\epsilon^2$, including odd orders. Expanding the binomial therefore gives
$$\mathbb E(1+u_\epsilon)^{4h}\le P_{h,\ell}(q)
=1+\frac{V_\ell}{B_\ell^2}\left[(1+B_\ell/\sqrt q)^{4h}-1-4hB_\ell/\sqrt q\right].$$
The original count uses $\alpha^{-h}\sum_\epsilon(C_\epsilon/(q+1))^{4h}$ for all row groups falling in one relative class. Replace its uniform worst-case estimate by this average bound. Accordingly (1) remains true with $g_\ell^{4h}$ replaced by $P_{h,\ell}(q)$.

For index 32 and $q\equiv3\bmod4$, choose $h=2$. At $q\ge688$, $\mu\ge681/128$, and $(681/128-3)^2>681/128$, giving the desired bad-event probability $<1/2$.

For $q\equiv1\bmod4$, use $(h,\ell,Q)=(2,6,2900)$ or $(4,7,550000)$. Set $\mu_0=(Q+1-4h)2^{1-4h}$, $m\le\sqrt Q$ and $\tau^2>(h-1)/\mu_0$. An explicit monotone upper bound for (1) is
$$U=\left(\frac{Q+1}{Q-3}\right)^{h\ell}
\left(1-\frac{Q+1}{4(Q-2)}\right)^{-h}
2^{-D_\ell}\prod_{s=3}^{\ell-1}(1+B_s/m)
\left[1+\frac{V_\ell}{B_\ell^2}((1+B_\ell/m)^{4h}-1-4hB_\ell/m)\right].$$
The conditional lower bound is $L=h^{-1}\prod_{i=0}^{\ell-1}(1-\tau-i/\mu_0)$. The following are exact rational bounds (finite decimals):
| h | ell | Q | m | tau | U < | L > |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 2900 | 53.85 | 0.21035 | 0.0456 | 0.0472 |
| 4 | 7 | 550000 | 741.6 | 0.42278 | 0.000254 | 0.000283 |

The verifier establishes $m^2\le Q,\tau^2>(h-1)/\mu_0$, positive factors and strict $U<L$. Each upper-bound factor is nonincreasing in $q$, and the true lower-bound factors increase with $\mu$. This yields the asserted ranges for all $q\ge Q$, not only at the endpoints. Apply the common criterion with the appropriate real Hadamard matrix.

The original complete character-pattern point files in [GH32](verification/V4_preserved/GH32/points.txt) and [GH64](verification/V4_preserved/GH64/points.txt) are byte-identical to the V7 inputs (SHA-256 respectively `419d52c9b28fc0de38a867fe1112dc73de9463b549c2b9d6811fcf7bb7c029ba` and `b86ed8120cd7222cbb8721af62127246bd1070188e637f544e8736f8b3bc4f6b`). The [new replay](DEC25B_RECHECK.log) checks the numerical comparisons and required domain counts and explicitly rechecks the two GH32 exceptional small-field witnesses. It does not count all point-list entries as independent results or claim a new full replay of their old geometric tests.

Original proof CC BY 4.0, original verification code MIT. ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation; it is not an author.
