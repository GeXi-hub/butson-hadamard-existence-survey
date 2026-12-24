# BH-010: index 20 (recovered and independently reconstructed)

Let q=p^e be an odd prime power. If q∈{179,241,281}, or q≥421 and q≡1 (mod 20), then GH(20q;EA(q)) and BH(20q,p) exist.

**Source and scope.** The source file `verification/index20/BH20q_verify.py` was produced in a parallel research session on 2026-12-24. It contains the finite fields and the two exact Walsh coefficient sums. Its run passed for 9,487 fields, including 179. The analytic proof below was reconstructed during the current audit, not copied from a recovered manuscript. It applies the already published Paley-section lifting method of A. Kolpakov, *Hadamard sections of Paley matrices*, https://hexagonmath.org/2612.01003v1 . No claim of priority for that method.

## 1. Lifting a section
Let R=(r_i) and C=(c_j) be disjoint h-element lists in F_q such that S_ij=χ(r_i−c_j) is a real Hadamard matrix, where χ is the quadratic character. For any nontrivial additive character ψ, use the unitary U_t(z,x)=q^(−1/2)ψ(tz²/2+xz). Completing the square gives
$$
(U_{r_i}^*U_{c_j})_{x,y}=q^{-1/2}\gamma_\psi\chi(c_j-r_i)
\psi\left(-\frac{(y-x)^2}{2(c_j-r_i)}\right),
$$
where γ_ψ=q^(−1/2)Σ_z ψ(z²/2), of absolute value 1. The product of block diagonal unitaries diag(U_r^*) (S⊗I_q)/√h diag(U_c) is unitary. Its entries are a common phase γ_ψ χ(−1) times (hq)^(−1/2) ψ(E), with E_(i,x),(j,y)=−(y−x)²/[2(c_j−r_i)]. Since this holds for every nontrivial ψ, Fourier inversion proves all additive differences between distinct rows are uniform. Any nonzero F_p-linear functional on the field projects E to BH(hq,p).

## 2. Finite fields
For 179,241,281 and every prime power 421≤q<960000 with q≡1 (mod20), the supplied program confirms R,C are disjoint lists of 20 distinct field elements and all 190 row pairs of their sign matrix have Hamming distance 10. For extension fields it tests irreducibility of the defining polynomial. It independently enumerates the required field orders and compares their set with DATA, then checks every record. Run:
```bash
python verification/index20/BH20q_verify.py
```
No expanded gigantic matrix is required because Section 1 proves the lift.

## 3. Analytic range q≥960000, q≡1 mod 20
Choose an element u of multiplicative order 10. Then U=〈u〉 lies in the squares and χ(−1)=1. For t∈F_q excluding 0 and U, let v(t)=(χ(1−tu^j))_(j=0,...,9). For a word w∈{−1,1}^10 let C_w(k)=Σ_j w_j w_(j+k mod10). Define W_ε for ε∈{±1} by
$$
(C_w(1),...,C_w(5))=\epsilon(2,-2,2,2,-2).
$$
For each sign the exhaustive sum over the 1,024 words gives |W_ε|=40. Fix a desired value s∈{±1} of χ(t) and count those t with v(t)∈W_ε. On the domain D=F_q\{0,U} all 11 signs are nonzero. Expand the 11-sign indicator:
$$
N_{\epsilon,s} = 2^{-11}\sum_{M\subseteq\{0,...,10\}} c_M
\sum_{t\in D}\chi\left(\prod_{j\in M}L_j(t)\right),
$$
where L_j(t)=1−tu^j for j=0,...,9, L_10(t)=t and c_M=Σ_(w∈W_ε) (∏_{j∈M,j<10}w_j)s^{1_{10∈M}}.
All roots of the 11 linear polynomials are distinct. For nonempty M of size d the quadratic-character Weil bound over F_q is (d−1)√q (and is zero for d=1). On restricting to D the additional error is at most 11−d since the d roots of the product already contribute zero. The leading term is 40(q−11). Exact enumeration in constants() gives, for both ε and either choice of s (absolute coefficients do not depend on s),
$$
\sum_{M\ne\emptyset}|c_M|(|M|-1)=38920,\qquad
\sum_{M\ne\emptyset}|c_M|(11-|M|)=47080.
$$
Thus
$$
2^{11} N_{\epsilon,s}\ge 40(q-11)-38920\sqrt q-47080>0
$$
for q≥960000. At q=960000 even replacing √q by 980 leaves a positive numerator 210880; the right side increases as a function of √q for √q≥√960000.

Take a with v(a)∈W_+ and χ(a)=1, and b with v(b)∈W_- and χ(b)=−1. Set R=U∪abU and C=aU∪bU. The four cosets are disjoint: a,b∉U, aU≠bU by opposite square classes, and ab∉U. Define circulant sign matrices A_ij=χ(1−a u^(j−i)), B_ij=χ(1−b u^(j−i)). The sign section on these ordered lists is
$$
S=\begin{pmatrix} A&B\\B^T&-A^T\end{pmatrix}.
$$
The form follows from χ(u)=χ(−1)=χ(a)=1 and χ(b)=−1. The prescribed opposite correlations at shifts 1,...,5 and C_w(10−k)=C_w(k) imply AA^T+BB^T=20I; circulants commute, and the cross Gram vanishes. Similarly A^TA+B^TB=20I. So SS^T=20I. Section 1 completes the proof.

## 4. Coverage
Kolpakov's published lifting theorem applies to any real Hadamard section and his general sufficient section bound q>(h−1)(2^(h−1)+1) covers h=20 for q>9961491. The new record is the explicit finite section data and the much smaller congruence-restricted sufficient threshold; no direct matching 421 bound or explicit 179,241,281 statement was located in bounded searches of indexed GitHub, arXiv, Hexagon and exact BH/GH parameter variants. The high-field part is overlapping known existence, not a wholly new infinite existence result. Other constructions and unindexed data are not exhaustively ruled out.
