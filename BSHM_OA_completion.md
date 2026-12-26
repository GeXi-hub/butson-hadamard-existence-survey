# BSHM-002–003 — Paired OA switching and fixed order-144 completion

These are restrictions on Hadamard completions, not a new classical orthogonal-array catalog and not an exclusion of every BSHM(144,66,6,−6).

## Construction and switching theorem (BSHM-002)

Let q=2u, u≥2, admit a real Hadamard matrix. For an index-one OA(q²,u,q,2) let F_i be the q×q² incidence matrix of its i-th parallel class, and F their vertical stack. Let H_i be any normalized order-q Hadamard matrix minus the all-one row. Stack X=(H_i F_i)_i. The incidence equations F_i F_iᵀ=qI, F_i F_jᵀ=J for i≠j and H_i H_iᵀ=qI, H_iᵀH_i=qI−J, H_i1=0 imply X Xᵀ=q²I and XᵀX=qFᵀF−uJ, with off-diagonal ±u. The nullspace condition Xz=0 is exactly Fz=c1: the kernel of each H_i is constant, and all class constants coincide by summing lines. For a sign vector c is even.

On the same points take a second index-one OA with u+1 classes and form Y by stacking its contrast rows plus the all-one row. Let A and B encode adjacency of different points sharing a line of the respective OA. Stacking X and Y diag(s), where s is a sign vector, gives a square Hadamard matrix if and only if for distinct x,y,
- s_x=s_y implies A_xy+B_xy=1;
- s_x≠s_y implies A_xy=B_xy.

Indeed the two Gram off-diagonals before switching are qA_xy−u and qB_xy−u; the diagonal norms sum to q². These conditions are their exact cancellation.

Assuming the completion exists, replace s by −s if needed so the common A-line sum c≥0. Each A-line has (q+c)/2 positives and (q−c)/2 negatives. In a mixed B-line, different signs must be adjacent in A and same signs nonadjacent; a fixed positive has its negative neighbors on distinct A-lines, so their number≤u and similarly the positives≤u. Thus mixed B-lines have u of each sign and induce K_(u,u) in A.

If s is constant, A and B are complementary. A pair of columns across the two arrays has no repeated ordered pair, hence their concatenation is OA(q²,q+1,q,2); conversely such a concatenation gives complementary graphs.

In the nonconstant case, each B-class has c more all-positive than all-negative lines, by the total sign sum qc. Distinct parallel classes cannot have oppositely signed monochromatic lines because they intersect. At a negative point x let m_−(x) be the number of monochromatic B-lines through it. Counting its positive neighbors in the two graphs gives u(u+1−m_−(x))=u(u+c/2). Similarly m_+(y)=1+c/2 for positive points. Hence c=0 or 2. For c=0 every point has exactly one monochromatic line, so these disjoint lines form one complete B-class, half of each sign. There are 2u² mixed lines. For c=2 no all-negative line occurs, each B-class has two all-positive lines, each positive point lies on two, and there are 2u²−2 mixed lines. These two cases are necessary, not sufficient. In particular c=2 at u=6 requires 70 mixed lines, not 72.

## Seven fixed partial matrices (BSHM-003)

Use the known five MOLS of order 12, attributed to Brendan McKay in the [SageMath MOLS_12_5 database](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/designs/database.html). The fixed input `oa/D` is a displacement representation of that known OA; it is not a new OA construction. Index points by (a,b,v)∈{0,…,11}×Z_3×F_2². The first level is a and other levels are 4(b+floor(d_aj/4) mod3)+(v xor (d_aj mod4)). Directly checking all 21 column pairs establishes strength 2. Delete column j (1-based; program h=j−1), and form X_j (66 rows) from the six classes. For each, the following are exhaustive sign-line counts and upper bounds on mutually orthogonal additional rows:

| j | sign lines modulo sign | upper bound | 12-point independent sets in OA graph | induced K6,6 |
|---:|---:|---:|---:|---:|
|1|29678|53|12|0|
|2|6530|39|12|0|
|3|19250|49|12|0|
|4|6530|39|12|0|
|5|238274|70|12|12|
|6|6530|39|12|0|
|7|221108|70|12|12|

These bounds are not asserted optimal. Every bound is less than 78, so no X_j admits a full order-144 sign Hadamard completion, including completions without an all-one row. This also excludes the specific 78-row stack of all seven OA contrasts plus 1, which contains each X_j. It does **not** settle whether that 78-row matrix admits one further orthogonal row, nor other arrays. The 2023 [RICCOTA talk](https://riccota2023.math.uniri.hr/wp-content/uploads/2023/07/Kharaghani.pdf) raises a related single-row extension question; no identification of its specific OA data with ours is assumed.

### Complete enumeration proof

For a six-class incidence F, solve Fz=c1 over all signs and all c, identifying z and −z by first coordinate +1. Let C_{χ,v}=(−1)^(χ·v) be the character matrix of F_2²; separately on each (a,b) set Uχ=(1/2)Σ_v Cχv z(a,b,v). All local transforms of four signs are either a single ±2 or four ±1 of product −1. Conversely these conditions imply the inverse transform is signs. The four transforms share their 36-coordinate parity pattern p.

Put x=(1−z)/2 and Fx=t1, where 0≤t≤12. The union of t levels of the deleted class supplies a particular solution x_t. Integer row swaps and additions on F, followed by division of all-even residual rows by 2, preserve necessary equations on integral null vectors. Continue until 67 independent rows mod2, the rational rank (constant plus six mutually orthogonal 11-dimensional contrasts). Project the mod2 nullspace to the sums on the four coordinates of each (a,b) and add the projections of x_t. Because U_0=2−Σ_v x, this contains every parity pattern p; no reverse lifting from this necessary condition is assumed.

For each retained non-index column j write d_aj=4b_aj+v_aj. For each χ and β∈Z_3 compute L_{χ,j,β}=Σ_a C_{χ,v_aj} Uχ(a,β−b_aj). Nontrivial characters require zero; the trivial character requires equal values 2c across β,j and, if the index class is retained, equal values 4Σ_b U_0(a,b). These are sufficient since the character transform is invertible. Write each homogeneous system Q Uχ=0. The included M inputs specify coordinate split, integer positive denominator d, and numerator matrix M satisfying Q_1 M=−d Q_2 with Q_1 full column rank (verified modulo 1000003). Thus pivotal coordinates are uniquely M U_free/d. Enumerate all free components with the prescribed parity, using splits and modular hashes only as necessary filters, never discarding hash collisions. Check exact divisibility, allowed values, and parity. Recover both signs of each normalized component. Join four components by partitioning even coordinates among single nonzeros and requiring product −1 on odd positions. For deletion 1, determine the trivial component's odd signs from the other three and enumerate its remaining even signs. Inverse-transform each output and independently verify all 72 line sums. The P inputs are checked to preserve the cell partition and FᵀF, covering parity pattern orbits and restoring them. I3 and I5 verify Gram-equivalence to deletion 2 for deletions 4 and 6. Counts (parity patterns / representatives) are 8192/8192, 32768/10924, 32768/3684, equivalent, 8192/932, equivalent, 8192/932. This gives the sign catalog sizes above without assuming sufficiency of mod2 patterns.

For deletion 1, each nontrivial character has 18 mutually orthogonal constraint rows of squared norm 12; averaging over b leaves dimension 6, the complementary part rank 12. The mean-zero null direction therefore has dimension 12. The three characters give orthogonal 12-spaces in the 78-dimensional complement. For a sign vector z, its normalized projection weight in one of these spaces is wχ/9 where
```
wχ = (3 Σ_ab Uχ(a,b)^2 − Σ_a (Σ_b Uχ(a,b))²)/48.
```
Positive weights 2,3,4,5 occur 264,492,696,72 times for each character. Each positive-weight orthogonality graph has maximum clique weight 34 by the exact branch-and-bound below. The residual 42-dimensional space contributes at most 42 by Bessel, hence the sign-row count≤floor(42+102/9)=53.

For deletion 2 and 3, exact search excludes 40- and 50-cliques, respectively. For deletion 5 and 7, respectively, 36 verified coordinate permutations act on 7,179 and 6,670 vertex orbits. The exceptions have 35 and 44 vertices of clique number≤10 and ≤9; the other orbit labels number 67 and 68. A 78-clique must include an adjacent same-label pair. Enumerate every canonical edge orbit (1,181,567 and 1,002,656), subtract the endpoints and exclude a 76-clique in the common neighborhood: 11,306 and 8,479 cases require recursive enumeration after the coloring test. Labels themselves need not be independent sets. After all branches return no, apply Verheiden's [seven-row completion theorem, Theorem 4.5](https://doi.org/10.7907/N7SA-NA13): 71 extra rows would give 137×144 and hence full completion, contradiction. This yields upper bound 70 rather than the weaker direct bound 77.

**Clique proof.** At each node greedy independent-set coloring is a sound upper bound because a clique meets each independent set at most once. For an unweighted k-clique, greedily cover with k−1 independent sets, and if uncovered points remain, branch on the first clique vertex among them; recurse only on its neighbors, excluding points already branched on. A clique must meet the uncovered set; every possible first point is visited. Weighted search orders vertices by nonincreasing weight and uses the sum of maximum weights of the independent color classes as a prefix upper bound. Use exact arithmetic and exact 144-bit Hamming-distance orthogonality tests. All orbit/edge data and coloring choices are independently checked from fixed sources; reference lists do not define the pruning domain.

The line counts in the final columns of the table are verified by increasing independent subsets of size 6 then 12 in the OA graph. For each 6-set intersect neighbor sets; whenever the common neighborhood has at least six points it is checked to be exactly six and independent. Each induced K6,6 is counted twice (its two sides). This provides an independent proof excluding the switched form: constant signs require 84 independent lines; mixed signs require at least 70 induced K6,6 lines, neither available.

**Replay:** `oa/audit.py full` and its GNU C++ dependencies in the certificate archive rederive all catalogs, verify the integer equations and all searches; `quick` alone is not a complete proof. The known OA input, the existing seven-row theorem, and the general OA construction are attributed, not counted as new discoveries.
