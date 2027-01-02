# 2 January 2027 — ordinary and circulant Butson proof archive cross-index

This is a bibliographic and evidence-registration increment. It adds **one scoped classification record (BHC-009)**, not a new order/phase existence point and not 1,040 independent theorems. It also links two supplementary archives for previously registered ordinary and circulant results. All frozen atlas versions and prior DOIs are retained.

## BHC-009 — 1,040 monomial equivalence classes in a specified BH(30,26) family

Xi Ge and Zihong Tian, *Constructions, equivalence classification and structural properties of Butson Hadamard matrices*, English R20, Section 3, [public preprint](https://gexi-hub.github.io/preprints/xg-2026-002/) ([main paper, version 2](https://gexi-hub.github.io/preprints/xg-2026-002/paper-v2.pdf)). Exact supplementary data and code: [concept DOI 10.5281/zenodo.25889108](https://doi.org/10.5281/zenodo.25889108), [fixed version DOI 10.5281/zenodo.25889109](https://doi.org/10.5281/zenodo.25889109). See [exact classification data and verification archive](BH30_26_CLASSIFICATION_VERIFICATION.zip).

**Theorem.** Let $p=13$, and for functions $f,g:\mathbb F_p\to\mathbb F_p$ define $D_w(t,z)=\#\{j:w(j+t)-w(j)=z\}$. Require $g(0)=0$, $g(-j)=g(j)$, $j\mapsto g(j)+j$ to be a permutation, and

$$
D_f(t,z)+D_g(t,z)=2+2[z=g(t)]+2[z=-g(t)]-2[z=t]-2[z=-t]
$$

for $t\ne0$ and all $z$. With the normalization $f(0)=f(1)=0$, there are exactly 24 ordered pairs. Replacing each $f(j)$ by $f(j+t)+c$ for $t,c\in\mathbb F_{13}$ produces 4,056 distinct pairs. Construct the prescribed bordered matrix $H$ as follows: $\omega=\exp(2\pi i/p)$, $F_{ij}=\omega^{f(j-i)}$, $G_{ij}=\omega^{g(j-i)}$, $D=G-2I_p$, $V=(e_1,e_{-1})$ with $e_a=(\omega^{ai})_i$, $U=V^\mathsf{T}$, and $P=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. Put

$$
A=\begin{pmatrix}I_2+P&U\\V&F\end{pmatrix},
\qquad B=\begin{pmatrix}I_2-P&-U\\-V&-D\end{pmatrix},
\qquad H=\begin{pmatrix}A&B\\B^*&-A^*\end{pmatrix}.
$$

Every $H$ is in $BH(30,26)$, and these 4,056 matrices fall into **exactly 1,040** classes under ordinary monomial equivalence (row/column permutations and multiplication by 26th roots of unity, not allowing transposition or global Galois automorphisms as additional equivalence operations). Hence there are **at least 1,040** classes of $BH(30,26)$ without the family restriction.

**Proof.** Write $Q=VV^*/p$. The permutation condition and evenness of $g$ imply $GV=G^*V=0$, hence $DV=D^*V=-2V$. Multiplying the displayed difference identity by $\omega^z$ and summing over $z$ gives

$$ FF^*+DD^*=(2p+4)I_p-2pQ. $$

The left term $FF^*$ therefore annihilates $V$; by normality of $F$, both $FV=F^*V=0$. From $V^*=PU$, this also yields $UF=UF^*=0$ and $UD=UD^*=-2U$. Commutativity of the circulant blocks gives $AB=BA$ and direct block multiplication gives both $AA^*+BB^*$ and $A^*A+B^*B$ equal to $(2p+4)I_{p+2}$. Therefore $HH^*=(2p+4)I_{2p+4}$, and every entry is a $2p$th root of unity.

For exhaustiveness of the function search, assign $g(i)=g(-i)$ successively for $1\le i\le6$, requiring all $g(i)+i,g(i)-i$ to be nonzero and distinct. Subtract the exact $D_g$ table from the right-hand side. Reject any negative residual, then assign $f(0)=f(1)=0$ and successively fill the remaining field positions. At each step decrement the residual counts for all newly determined ordered differences, pruning only if some residual becomes negative. Each ordered difference is counted once; each complete surviving assignment has the required multiplicity sum and zero residual. Two integer implementations (C++ and a distinct Python placement order) find 24 normalized pairs. In every normalized pair $g(1)$ is 6 or 7, with 12 of each.

The normalization loses no valid pair: since $g$ is even, the involution $j\mapsto-j-1$ pairs opposite differences, with a single fixed point of zero difference, so $D_g(1,0)$ is odd. The right side is even, giving a positive odd $D_f(1,0)$ and an adjacent equal-value position. Thus translation and adding a constant normalize any $f$. The enumeration shows $g(1)\ne0,\pm1$ for every normalized pair, so the right side at $(1,0)$ is 2. Both counts are then exactly one, making the normalization unique. Each normalized pair generates $13^2$ distinct pairs and their images are disjoint between normalized seeds. The generating rows determine the functions, so these are 4,056 distinct matrices.

Let $f^-(j)=f(-j)$. The involutions $(g,f)\mapsto(g,f^-)$ and $(g,f)\mapsto(-g,-f^-)$ preserve the equations and are realized by monomial operations. In the first case simultaneously negate the field indices and swap the two top indices in each large block row and column. In the second, swap the large block rows and columns, multiply the first large block row and second large block column by $-1$, and then swap the two top indices simultaneously. They commute. The two elements which change the sign of $g$ have no fixed points, while 104 pairs satisfy $f=f^-$. Burnside's lemma gives $(4056+104)/4=1040$ orbits, hence at most 1,040 classes.

For inequivalence, set $b_{ij}(z)=\#\{l:H_{il}\overline{H_{jl}}=\zeta_{26}^{z}\}$ and $q_{ij}(k)=\sum_z b_{ij}(z)b_{ij}(z+k)$ for $0\le k\le13$, taking $q_{ii}=0$. The row/column datum obtained by lexicographically sorting the lists of vectors $q_{ij}$ first over $j$ and then over $i$ is invariant under ordinary monomial equivalence: row phase multiplication shifts $b_{ij}$, column phase multiplication cancels, column permutations preserve multiplicities, and row permutations reorder the data. For the 4,056 matrices the exact integer enumeration yields 1,040 distinct invariant lists, 52 with multiplicity two and 988 with multiplicity four. This proves the matching lower bound, hence equality within the family. The complete proof, data, and both implementations are given in the sources linked above. ∎

**Scope and provenance.** BH-047 already records ordinary BH(30,26) existence (the $p=13$ case of Conjecture 1 of Czifra, Matolcsi and Szöllősi, [arXiv:2511.11230](https://arxiv.org/abs/2511.11230), [published article](https://doi.org/10.1007/s10801-026-01584-x)). BHC-009 is a separate classification record linked to BH-047, not another existence result. The earlier BH-047 proof notes a *pending* 27,040-class statement; that was not an adjudicated result and is not imported into this register. Only the displayed 1,040-class family and its unrestricted lower bound are supported here. The exact global number of BH(30,26) classes is not asserted. This registration is not a worldwide priority determination.

## Ordinary BH — supplementary nonexistence archive

Xi Ge and Zihong Tian, *Nonexistence of Butson-type Hadamard matrices with two prime-power phase factors*, [public English preprint](https://gexi-hub.github.io/preprints/xg-2027-001/). The consolidated English supplementary archive V1.1.0 is [concept DOI 10.5281/zenodo.25866483](https://doi.org/10.5281/zenodo.25866483) ([fixed version DOI 10.5281/zenodo.25870318](https://doi.org/10.5281/zenodo.25870318)). It contains complete supplementary proofs, the 4,727-parameter index, fixed inputs, exact verification programs and recorded certificates/replays. Please use the supplement's theorem-to-certificate correspondence and its scope when assessing the indexed exclusions; the 4,727 entries are not 4,727 independent theorems or first-discovery claims. The related existing ordinary BH records retain their original sources, dates and DOI citations. This is an archive linkage, not an addition of 4,727 unreviewed atlas points.

## Circulant BH — consolidated supplementary archive

Xi Ge, Xiaodong Niu and Zihong Tian. [Concept DOI 10.5281/zenodo.25891323](https://doi.org/10.5281/zenodo.25891323), [fixed version DOI 10.5281/zenodo.25891324](https://doi.org/10.5281/zenodo.25891324). The deposit contains the English supplementary mathematical proofs, exact verification code, data and manifests supporting the circulant results, separate from ordinary BH. The fixed lists are 64 individual parameter pairs (52 exclusions supported by the recorded arguments, two excluded by earlier external literature, 10 unresolved) and 4,900 order/odd-part families (4,620 excluded for all allowed powers of two and 280 not fully adjudicated). All 55 specified two-prime support families are classified. These are counts within prescribed comparison sets, not global classifications or independent new results; in particular no unrestricted claim for all order-400 phase orders is made.

The repository already contains [the 4,900-row table](CBH_II_Parameters_R6.csv) and [the 55-row table](CBH_II_Pairs_R6.csv). Both are byte-identical to the corresponding files in the supplementary archive preparation:
- CBH_II_Parameters_R6.csv: SHA-256 d129e88e6ffb17a0818c12bd557da8a05518774fd078eaf9647b5e5fedeb2ad9
- CBH_II_Pairs_R6.csv: SHA-256 72a3e95b3c101043957f0e0dad8357df28504b9cbed23c8ceab0d7cf5566e1c1

The prior-registration mapping in the supplement identifies BH-031–046, BH-052–057 and BH-059–061. Existing source records are linked to the new supplement without duplicate registration. Earlier existence implications (including Do Duc and Schmidt) remain credited. The Leung–Chue–Zhao article and relevant Zhao thesis were not fully available in the historical comparison; global priority remains unestablished.

All existing fixed-version DOI links are preserved. Cite the actual fixed-version proof archive for reproducibility; the concept DOI is the stable all-versions citation used in the corresponding paper.
