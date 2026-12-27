# Additional circulant Butson nonexistence results — 25 December 2026

CBH$(n,h)$ refers only to a perfect sequence of length $n$ over $\mu_h$, or equivalently a circulant Butson matrix. None of these exclusions implies nonexistence of an unrestricted BH$(n,h)$. Theorems S/S′ and E1 and other existing results are external ingredients or overlap, not new claims.

<a id="bh-038-proof"></a>
## BH-038. Square-free multiplier, missing repeated prime

Let $p$ be an odd prime, $r\ge2$, $d>1$ square-free, and $p\nmid dh$. Write $M=\operatorname{lcm}(d,h)$ and for each prime $q\mid d$ write $M_q=M/q^{\nu_q(M)}$. Suppose each such $q$ satisfies at least one of
- (A) $q^{p-1}\not\equiv1\pmod{p^2}$ and $p\nmid\operatorname{ord}_{M_q}(q)$ (order modulo 1 is 1);
- (B) $-1\in\langle q\bmod p^r M_q\rangle$.

Then CBH$(dp^r,h)$ does not exist. The $d=1$ case is deliberately excluded from the research claim: prime-power necessity is already known.

**Proof.** Suppose a perfect function $A:C_d\times C_{p^r}\to\mu_h$ exists. Put $\xi=\zeta_{p^r}$, $\omega=\zeta_p$, $b=p^{r-1}$, $K=\mathbb Q(\zeta_M,\omega)$, $L=K(\xi)$. The Fourier values $X_s=\sum_{g,x}A(g,x)\zeta_d^{sg}\xi^x$ satisfy $X_s\bar X_s=dp^r$. The automorphism $\sigma$ fixing $\zeta_M$ and sending $\xi\mapsto\xi^{1+p}$ generates $\operatorname{Gal}(L/K)$.

At primes over $p$, $\sigma$ is in inertia. For $q\mid d$, under (A), take $e=(p-1)\operatorname{ord}_{M_q}(q)$: $q^e=1\bmod M_q$, $v_p(q^e-1)=1$, so a Frobenius power on the prime-to-$q$ conductor induces $\sigma$, with inertia on the $q$ part; hence it fixes all primes over $q$. Under (B), complex conjugation fixes all primes over $q$, and all valuations of $X_s$ there are half those of the rational integer $dp^r$, invariant under $\sigma$. Consequently $\sigma(X_s)/X_s$ is a unit with all conjugates of modulus 1, hence a root of unity (Kronecker). Its relative norm is 1. The prime-to-$p$ part is fixed and has order prime to the extension degree $b$, so is trivial. Write the ratio $\xi^a$; the exponent sum $\sum_{j=0}^{b-1}(1+p)^j$ has $p$-valuation $r-1$, implying $p\mid a$. Removing a suitable power of $\xi$ gives a fixed element. Thus each $X_s$ is in exactly one of the distinct basis lines $\xi^tK$, $0\le t<b$.

Define $B_t(g)=\sum_{y=0}^{p-1}A(g,t+by)\omega^y$ and $P_t(Z)=\sum_g B_t(g)Z^g$. The sets $S_t=\{s:P_t(\zeta_d^s)\ne0\}$ partition $C_d$, and on $S_t$ their squared moduli equal $dp^r$. An empty $S_t$ forces $B_t(g)=0$ by Fourier inversion. Irreducibility of $\Phi_p$ over the phase field forces each corresponding physical $p$-tuple constant. By summing the perfect correlations over shifts $(0,bk)$,
$$\sum_{t,g}\left|\sum_y A(g,t+by)\right|^2=dp^r.$$
Each empty block contributes $dp^2$, so at least $b-p^{r-2}=p^{r-2}(p-1)\ge2$ sets are nonempty.

Now fix a $q$-point coset $D=s_0+(d/q)C_q$ in the frequency index, $q\mid d$, and suppose $k=|D\cap S_t|>0$. For $s\in D\cap S_t$, the integral polynomial $P_t$ is divisible over the cyclotomic integer ring by the monic factors $(Z-\zeta_d^u)$ for $u\in D\setminus S_t$ (successive monic division). With $v(q)=1$, each difference $\zeta_d^s-\zeta_d^u$ has valuation $1/(q-1)$. Consequently $v(P_t(\zeta_d^s))\ge(q-k)/(q-1)$ and the conjugate satisfies the same lower bound at the same prime. Since $v(dp^r)=1$ (square-free $d$), we have $k\ge(q+1)/2$. Thus any intersecting part occupies strictly more than half of the coset, which precludes two different parts. Every $q$-coset lies inside one part; the prime-order subgroups generate $C_d$, so all frequencies lie in one part, contradiction. □

The field descent is classical (Schmidt, Leung–Schmidt; also the public E1 concentration step). The extra step here is the frequency-coset divisibility argument with square-free multiplier, coupled with physical block energy. No novelty is claimed for already known cases.

<a id="bh-039-proof"></a>
## BH-039. Order $8\cdot3^r$

Let $r\ge2$, $3\nmid h$, and $h=2^a m$ with $m$ odd and $3\nmid\operatorname{ord}_m(2)$. Then CBH$(8\cdot3^r,h)$ does not exist.

**Proof.** The descent argument in BH-038 holds with $p=3,d=8$ because $2^2\not\equiv1\pmod9$ and the order condition places the relative Galois group in the decomposition group at 2, after inertia is included. The factor $d$ need not be square-free for descent or the energy identity. For a nonzero Fourier coefficient on $C_8$, differences from the seven other roots have 2-adic valuations $1,1/2,1/2,1/4,1/4,1/4,1/4$ of sum 3. A part $S_t$ with at most two frequencies would force valuations at least $3-1=2$ for both the coefficient and its conjugate by monic division, contrary to $v_2(8\cdot3^r)=3$. Thus every nonempty part has at least three indices. For $r\ge3$, the energy inequality from BH-038 gives at least six nonempty parts, impossible in $C_8$. For $r=2$ an empty block would exhaust the energy, forcing every other physical three-term sum to vanish. Three roots of unity of unit modulus can sum to zero only in an equilateral triple, requiring $3\mid h$, contradiction. Thus all three blocks are nonempty and would need at least nine frequencies, impossible. □

<a id="bh-040-proof"></a>
## BH-040. CBH(99,77) does not exist

This case is not covered by the preceding multiplier criterion. It uses an algebraic reduction followed by [an exact finite-field certificate](verify_cbh99_77.cpp); two independent fields were replayed.

**Proof.** Set $\xi=\zeta_9,\omega=\zeta_3$ and $X_s=\sum_{g,x}A(g,x)\zeta_{11}^{sg}\xi^x$, $s\in C_{11}$. These have $X_s\bar X_s=99$. Let $\sigma$ fix $\zeta_{77}$ and send $\xi\mapsto\xi^4$. We first show that $R_s=\sigma(X_s)/X_s$ is independent of $s$.

At any prime over 11 put $\pi=\zeta_{11}-1$ with valuation 1, $z_s=(\zeta_{11}^s-1)/\pi$. The $z_s$ reduce to eleven distinct residues. Both $X_s$ and $\bar X_s$ are evaluations of degree-at-most-ten polynomials $F,H$ in $z_s$ (use exponents modulo 11 for the conjugate), with degree-$k$ coefficients divisible by $\pi^k$. Let $a,b$ be the minimum coefficient valuations. Since $v(99)=10$, $a+b\le10$. After division by $\pi^a,\pi^b$, the reductions are nonzero polynomials of degrees at most $a,b$. If $a+b<10$ their product vanishes on eleven distinct residues despite degree at most ten, impossible. So $a+b=10$, and the reduced product equals a fixed nonzero constant on eleven points, hence identically. Both reductions are nonzero constants. Thus all $X_s$ have the same valuation as $X_0$ at every prime over 11 and $X_s/X_0=1\bmod\pi$. At primes over 3, $\sigma$ fixes the primes by inertia, and other primes do not divide the values. Therefore $R_s/R_0$ is an algebraic unit with all conjugate moduli 1, and its relative norm is 1. Kronecker implies it is a root of unity; its prime-to-3 part is trivial and the norm on $\mu_9$ forces it into $\mu_3$. At a prime over 11 we have $R_s/R_0=\sigma(X_s/X_0)/(X_s/X_0)=1\bmod\pi$, since the latter ratio is 1 at *every* prime over 11. The three roots of unity of order dividing 3 have distinct reductions at 11. Hence $R_s=R_0$.

Writing $Y_g=\sum_x A(g,x)\xi^x$, Fourier inversion gives $\sigma(Y_g)=R_0Y_g$. Each nonzero $Y_g=a+b\xi+c\xi^2$ therefore has three equal-modulus conjugates over $\mathbb Q(\zeta_{77},\omega)$, equivalently
$$b\bar a+c\bar b+\omega^{-1}a\bar c=0.$$
The coefficients are sums $u+\omega v+\omega^2w$, $u,v,w\in\mu_{77}$. If a nonzero $Y_g$ has only one coefficient, then $R_0$ is one of $1,\omega,\omega^2$, so all $X_s$ lie in one basis line; the energy argument of BH-038 excludes a single active block for $p=3,r=2,d=11$. Exactly two nonzero coefficients cannot cancel the displayed relation. It remains to exclude three.

Reduce in a field $\mathbb F_P$ with $P=700001149$ or $840002857$, both primes with $231\mid P-1$ and $9\nmid P-1$; send the roots to powers of an element of order 231 and keep formal conjugation by negating root exponents. Each nonconstant triple has both reductions (value and formal conjugate) nonzero as verified. Modulo common $\mu_{77}$ phase and cyclic rotation of the triple, there are 1976 representatives: rotation multiplies the sum by a cube root. Thus every nonzero candidate is a listed representative times a root in $\mu_{231}$. Normalize $a$ by a common phase; enumerate every representative for $b,c$ and all relative roots for $b$. Write $A=\bar a,B=\bar b$ for formal conjugates and $D=bB-aA$. If $D=0$, compatibility of the equation and its conjugate would give $(b/a)^3=\omega^{-1}$, impossible because the field has no primitive ninth root. For $D\ne0$, solving the two equations gives
$$c=(-b^2 A+\omega^{-1}a^2B)/D.$$
The certificate computes $c$ and its corresponding formal conjugate for every choice of $a,b$ and every relative phase. It tests its product against all 1976 representative products; for each match checks whether the ratio to that representative is in $\mu_{231}$. The claimed complex equality would necessarily survive these exact tests. Both finite fields gave zero candidates, so the complex equation has no such three-term nonzero solution. □

<a id="bh-041-proof"></a>
## BH-041. Repeated-prime exponent bound beyond squares

Let $p$ be odd, $r\ge3$, and $G$ an abelian group of order $d>1$, with $p\nmid d$. If $d<p$ for odd $r$ or $d<p^2$ for even $r$, then BH$(G\times C_{p^r},h)$ implies $p^{\lceil r/2\rceil}\mid h$. For square-free $d$, the cyclic case has existence iff $dp^{\lceil r/2\rceil}\mid h$ when $d$ is odd, or $2dp^{\lceil r/2\rceil}\mid h$ when $d$ is even. The latter sufficiency is known, and the once-dividing prime conditions are external. No prime-power ($d=1$) priority claim is retained.

**Proof.** Supposing the exponent is smaller, enlarge the phase by a $p$-power so $v_p(h)=a=\lfloor(r-1)/2\rfloor\ge1$. Let $q=p^a$, $m=p^{r-a}$, $K=\mathbb Q(\zeta_{\operatorname{lcm}(h,\exp G)})$, $L=K(\xi)$ with $\xi=\zeta_{p^r}$. For $t\in C_m$ and $g\in G$, put $B_{t,g}=\sum_{y=0}^{q-1}A(g,t+my)\zeta_q^y$, $b_{t,\chi}=\sum_g\chi(g)B_{t,g}$, $X_\chi=\sum_t b_{t,\chi}\xi^t$. Then $X_\chi\bar X_\chi=dp^r$. At any prime over $p$, normalize $v(1-\xi)=1$. The degree and ramification index over $K$ are both $m$, so $v(K^\times)=m\mathbb Z$ and $v(\lambda)=m$ for $\lambda=1-\zeta_q$. Expansion in the basis $(\xi-1)^j$, $0\le j<m$, with coefficients in $K$ has terms of distinct valuations mod $m$. Integral triangular change of basis gives $v(b_{t,\chi})\ge m\lfloor v(X_\chi)/m\rfloor$. Apply the same argument to the conjugate at the same prime. Since $v(X_\chi)+v(\bar X_\chi)=r\varphi(p^r)$ is a multiple of $m$, the floors lose at most one $m$. Hence $\lambda b_{t,\chi}\bar b_{t,\chi}/p^r$ is integral at all primes over $p$, and elsewhere integral because the denominator is a power of $p$.

Put $\beta_t=p^{-r}\sum_g|B_{t,g}|^2$. Parseval over $G$ and $p\nmid d$ give $\lambda\beta_t$ integral. Over relative Galois embeddings $\xi\mapsto\xi$ times every $m$th root, Parseval gives $\sum_t\beta_t=d$. Every conjugate of $\beta_t$ lies in $[0,dq^2/p^r]$, strictly below 1 by the assumed bounds on $d$.

A short norm argument closes the proof without any stronger trace lemma: $\lambda^2\beta_t(1-\beta_t)=(\lambda\beta_t)(\lambda-\lambda\beta_t)$ is integral, and each conjugate has absolute value at most $|1-\zeta_q^j|^2/4<1$ since $q$ is odd. Its integer absolute norm forces zero, so $\beta_t=0$ or 1. The strict block bound excludes 1, contrary to total energy $d>0$. This proves necessity, with $r=2$ expressly excluded from this proof.

The square-free cyclic multiplier classification follows from Theorem S′ for every once-dividing prime, the repeated-prime bound above, and known Do Duc–Schmidt sufficient conditions. For illustration, one explicit prime-power sequence uses $F(x+qy)=\zeta_q^{xy}$ at exponent $2a$ and $F(x+qy)=\zeta_{pq}^{xy}\zeta_p^{y^2}$ at exponent $2a+1$, with $0\le x<q$, $y$ modulo $q$ or $pq$ respectively. For a shift $u+qv$, if $u\ne0$ the coefficient of $y$ is congruent to $u$ mod $q$ (carry changes only multiples of $q$), giving zero by a full geometric sum. If $u=0$ in the odd case, the sum over $y$ cancels for $p\nmid v$, otherwise $v=pw$ and the sum over $x$ cancels for nonzero $w\bmod q$. The even case is the same Frank construction. Combine coprime factors by CRT. The construction is prior art, not independent novelty. □

## Attribution and comparison

- [Do Duc–Schmidt (2019)](https://arxiv.org/abs/1903.07310), sufficient constructions and cyclic prime-power necessity; [Do Duc (2019)](https://arxiv.org/html/1903.07334), conditional field descent and Theorem 3.3 self-conjugate missing-prime obstruction.
- [acprk Theorem S′ and E1](https://github.com/acprk/butson-hadamard-prime-once/tree/f1660eb289df4a87f9cce0271775b4fcfe1c34bb), including field descent/concentration, and its [64-case snapshot](https://github.com/acprk/butson-hadamard-prime-once/blob/f1660eb289df4a87f9cce0271775b4fcfe1c34bb/results/remaining-open-cases.json); these are public results, and the snapshot is criterion-relative, not a globally verified open list.
- [Leung–Schmidt–Zhao 2026, arXiv:2611.39328v1](https://arxiv.org/abs/2611.39328v1) already covers the entire prime-square order $p^2$. It is excluded from new-result counts.
- [Shi–Deng (2026), arXiv:2605.13558v3](https://arxiv.org/abs/2605.13558v3) treats diagonal order/phase $2\cdot3^a7^b$ and other stated GBF cases. [aiXiv:2612.03301](https://aixiv.online/problems/existence-of-circulant-butson-hadamard-matrices) reports ternary phases at $3m$ with $3\nmid m$; these do not directly match the 30 exact points in this supplement.
- [Leung–Chue–Zhao (2025)](https://doi.org/10.1007/s10623-025-01723-8), full text unavailable, and Zhao's related thesis, not retrieved. Priority remains provisional, not a world-first or peer-review claim.

The 29 arithmetic point exclusions plus the separately certified (99,77) are entries of the specified public snapshot. Known phase-divisibility and self-conjugacy obstructions are not counted as original. See the separate coverage audit and exact replay.

ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation. Code MIT; original proofs/data CC BY 4.0; third-party rights remain with their owners.
