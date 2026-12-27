# Row and column point restrictions at order 32

## Statements

Let a Butson matrix $H\in BH(32,7^a5^b)$, $a\ge1,b\ge2$, have entries
$H_{ij}=\zeta_{7^a}^{x_{ij}}\zeta_{5^b}^{y_{ij}}$. Over $\mathbb F_5$, put
$T=I-32^{-1}J$, $Y=T(y\bmod5)T$, and suppose $\operatorname{rank}Y=3$.
Write $Y_{ij}=A_i\cdot B_j$ in a full-rank factorization. Let $\mathcal A,\mathcal B$
be the sets of distinct row and column points, with sizes (h,l);
$\Delta S$ denotes the set of projective directions of nonzero differences in $S$.
Write $\mu_A,\mu_B$ for point multiplicities.

1. $\max(h,l)\le25$.
2. If $\Delta\mathcal B$ contains all 31 directions of $\mathbb F_5^3$, then
   $4\le h\le6$, $\mu_A(0)\ge7$, and all nonzero point multiplicities of
   $\mathcal A$ are multiples of 5. The transposed assertion also holds.

These are conditional structural restrictions, neither unrestricted nonexistence of
$BH(32,7^a5^b)$ nor an assertion that 25 can occur. They refine the earlier
rank-three restrictions. The two results share the proof below. In particular if both sides have at least seven points, each misses a difference direction and projects injectively onto a two-dimensional quotient along that direction.

## Phase identities

For general primes $p>q$, order $n=p+sq$, $1\le s<p$, $b\ge2$, the
Lam–Leung two-prime decomposition (Corollary 3.4, [J. Algebra 224 (2000)](https://doi.org/10.1006/jabr.1999.8089))
writes each off-diagonal row or column quotient multiset as rotated prime cycles.
The equation $pu+qv=p+sq$ forces exactly one $p$-cycle and $s$ $q$-cycles.
On the former the $q^b$-phase exponent difference is constant and the
$p^a$-phase differences are distinct; on each latter cycle the $p^a$ exponent
is constant, and the $q^b$-exponents traverse a coset of its subgroup of order $q$.
Since $b\ge2$, the latter exponents are constant modulo $q$ on each cycle.

Multiplication by row and column phases permits taking the modulo-$q$
exponent matrix to be $T(y\bmod q)T$, with both sums zero. In fact the sum
of exponents of a row difference modulo $q$ is p times the value on
the $p$-cycle, so right centering makes that value zero; left centering
preserves the row differences. Transpose for columns. If $u$ is a nonzero
row-difference vector (or its nonzero scalar multiple), its column-fiber counts
$N_B(u,t)=\#\{j:u\cdot B_j=t\}$ satisfy
$$
N_B(u,0)=p+qk_0,\quad N_B(u,t)=qk_t (t\ne0),\quad
\sum k_t=s, k_t\ge0. \tag{1}
$$
The transpose gives the analogous condition on row fibers. Full rank implies that
both point lists sum to zero. Let $S_B(u)=\sum_t\binom{N_B(u,t)}2$.

For $C_{ij}=\zeta_{q^b}^{y_{ij}}$ every off-diagonal scalar product of rows or
columns of $C$ has magnitude $p$; by (1) the exponent $c_{jk}$ in
$g_{jk}=\sum_v C_{vj}\overline C_{vk}=p\zeta_{q^b}^{c_{jk}}$ is zero modulo $q$.
Therefore for any row $i$,
$$
\sum_{j,k}C_{ij}\overline C_{ik}\overline g_{jk}
=\sum_v|\langle C_i,C_v\rangle|^2=n^2+(n-1)p^2.
$$
Subtract the diagonal and divide by $p$. Average under the $q$ automorphisms
with exponent $1+tq^{b-1}$, $t\in\mathbb F_q$. Only terms with exponents
zero modulo $q$ remain; their real parts are at most one. Thus for every row
point $u$,
$$
2S_B(u)\ge p(n-1). \tag{2}
$$
The transpose holds for every column point.

Now take $p=7,q=s=5$. If a nonzero point $u$ also lies in a row-difference
direction, (1)–(2) force its projection on the opposite point list to miss a
nonzero value: the two five-value possibilities have $S_B=106,96<217/2$.
For a repeated such row point with exactly four projection values, the possible
multiplicities (zero value first) are
$$
(7,15,5,5),\quad(12,10,5,5),\quad(17,5,5,5). \tag{3}
$$
Indeed the fourth possible distribution ((7,10,10,5)) has $S_B=121$.
Averaging the scalar-product identity over *all* field automorphisms, the
averaged real contribution of a root of unity of order 1, 5, or greater than 5
is respectively (1,-1/4,0). Each row contributes (217/2) over the 121
unordered same-fiber column pairs; terms from different fibers have zero
average. For two rows with point $u$, write $d_j=y_{ij}-y_{i'j}$.
For a same-fiber pair with $d_j\ne d_k$, at least one of the two roots in the
averaged scalar-product identities differs from 1, so the total loss is at least
one. There are at most $242-217=25$ such pairs. On the other hand $d_j$ has
one possible exceptional value with total multiplicity at most 12 (its seven
occurrences in the 7-cycle and at most one in each of five 5-cycles); all other values have multiplicity at most 5.
Within any fiber of the discarded distribution each multiplicity is at most 10.
For all nonexceptional multiplicities $m\le5$, $\binom m2\le2m$; for the
exceptional value $m\le10$, $\binom m2\le (9/2)m$. Its total weight is at most
12. Thus the number of equal pairs is at most $2\cdot32+(5/2)\cdot12=94$.
At least $121-94=27$ are unequal, a contradiction.

A useful rank-three fiber observation for the general primes: suppose the row list
contains zero, all nonzero multiplicities are multiples of $q$, with their sum
(qL). For $u\ne0, t\ne0$ and $N_B(u,t)=q$, the number of distinct difference
directions in that fiber is at most
$$
\left\lfloor\frac{L-1}{\lceil(p-1)/q\rceil}\right\rfloor. \tag{4}
$$
For distinct $B_j,B_k$ in the fiber with $v=B_j-B_k$, comparing a zero
row with any row at a nonzero scalar multiple of $u$ shows that those $q$
indices constitute one $q$-cycle. The $p^a$-exponent differences at (j,k)
are consequently equal across all rows on the $u$-line, including all zero
rows (compare with a fixed nonzero row). The $p$-cycle of columns (j,k) has
$p$ distinct $p^a$-exponents, and all its row points lie in $v^\perp$.
At least (p-1) indices lie off the $u$-line, consuming at least
$\lceil(p-1)/q\rceil$ groups of $q$ indices. In dimension three, each point
off the $u$-line determines at most one direction orthogonal to both it and
$u$; the groups for different directions are disjoint. At most (L-1) groups
are off the line, proving (4). If the bound is at most two, the points are
collinear, since three noncollinear points determine three directions.

## All-direction case (statement 2)

Assume $\Delta\mathcal B$ is all directions, and put $c=\mu_A(0)$.
For the 31 projective vectors $v$, write $N_A(v,0)=7+5t_v$. Each nonzero
point is orthogonal to six directions, so
$\sum_v N_A(v,0)=192+25c$ and $\sum_v t_v=5(c-1)$.
Hence $c\ge1$. If $c=1$, all $t_v=0$. Summing over six planes through any
line gives $42=32+5(c+w_e)$ where $w_e$ is the nonzero weight on the line.
Thus $w_e=1$, the row points are distinct, and
$\sum_v S_A(v)=6\binom{32}{2}=31\cdot96$.
Each $S_A(v)\ge96$ by (1); equality for every direction contradicts (2) for a
nonzero column point. Thus $c\ge2$.

Set $W=\mu_A-2\delta_0$, nonnegative of total weight 30. Every affine plane
has weight divisible by 5 and every plane through zero has weight at least 5.
Condition (2), applied to three independent column points (all directions are
column-difference directions), permits subtracting one missing value from each
of the three coordinate functionals. Hence the support of $W$ is in
$\Omega=(\mathbb F_5^\times)^3$, recording the translated origin $o\in\Omega$.

If all weights of $W$ are multiples of 5, it consists of six points of weight
5 counted with repetition. If none equals $o$, their six lines in the dual
projective plane must cover all 31 directions. Equality in the bound
$6+5\cdot5=31$ forces distinct concurrent lines (each later line meets the
previous union in just one point). Then the row points span at most a plane,
contradicting rank three. Consequently $W(o)\ge5$, yielding statement 2.

Otherwise reduce $W$ pointwise modulo 5 to $U:\Omega\to\{0,1,2,3,4\}$.
The affine-plane conditions are equivalent to
$$
\sum_{\Omega}U(t,x,y)t^i x^j y^k=0\pmod5,\qquad i+j+k\le4. \tag{5}
$$
Indeed the sums against powers of every linear form vanish; comparison of
coefficients is valid because the degrees are less than 5 and the relevant
factorials are invertible. Conversely $1-(L-a)^4$ is the plane indicator.

**Finite step A: all residue arrays.** In $k$ nonempty layers of the first
coordinate each layer has weight divisible by 5 and all its moments of degree
$\le5-k$ vanish (multiply by linear factors isolating it). Weight-5 and
weight-10 layers with first moments zero number 608 and 120896; none of the
former has second moments zero and none of the latter has moments through
degree three zero. Thus for two layers the weights are 15 each, for three
10 each, and for four at most 15 each. To see the completeness of the
remaining enumeration, write $m_{ij}=\sum U(t,x,y)x^iy^j$.
The inverse on the nonzero-coordinate box is
$U(t,x,y)=\sum_{0\le i,j\le3}m_{ij}x^{-i}y^{-j}$.
Moments through degree four leave just three free coefficients, equivalently
$xy(\alpha+\beta x+\gamma y)$; moments through degree three leave
(xyQ(x,y)), $\deg Q\le2$, with 16 weight-15 arrays. For a fixed ordered list
$t_1,\ldots,t_k$, the $j$-th layer must satisfy
$$
\sum_{i=1}^j m_{uv}(t_i)\prod_{
u=j+1}^k(t_i-t_
u)=0,\qquad
u+v\le4-k+j .
$$
Its last coefficient is invertible. For each (u,v) these products form a basis
of the needed univariate moments, so the recursion is necessary and sufficient.
The two independent enumeration routines `box.cpp` and `independent.cpp`
list exactly 448 arrays of weight 25 (64 one-layer,384 four-layer), and 28544 of
weight 30 (256,768,3520,24000 for one through four layers). No other positive
weight survives. All 28992 arrays also pass all 155 plane equations.

**Finite step B: row classification.** For weight 25 add five at an arbitrary
box point; keep weight 30 unchanged. This gives $448\cdot64+28544=57216$
lifts; the 384 transformations permuting and scaling coordinates reduce these
to 190 representatives. For each representative enumerate all 64 locations
of $o$, requiring spanning and positive plane weights through $o$, using
`classify.py`. Let $D_A$ be directions from $o$ to nonzero row points,
$M_A$ directions with a missing parallel plane, and compute differences.
There are 2043 cases with 31 difference directions, each
$|D_A|\ge13,|M_A|\le10$; 980 cases have 19 difference directions. Both sides
cannot have 31 differences: each would be a nonzero-residue case from this
classification (six points can give at most 15 directions), while (1)–(2) imply
$D_B\subseteq M_A$, a contradiction.

The 980 cases all have 14 points including $o$, 13 on a plane, one of weight
5 outside. The script compares their weighted plane arrays against all 2000
distinct affine transforms of
$$
F=\begin{pmatrix}1&3&1&0&0\\2&1&2&0&0\\0&1&0&2&2\\2&0&2&3&3\\0&0&0&0&0\end{pmatrix}.
$$
Take this plane at third coordinate 0 and exterior point at ((0,0,1)).
The affine change is applied to row points with subtraction of $o$ for the
pairing, and to column points by inverse transpose. In particular projection
missingness and differences are invariant. Write $X=\operatorname{supp}F$
and column points as ((u,t)). For $u\ne0$, the projected row values are
$\{u\cdot x:x\in X\}\cup\{t\}$ up to translation, so only the three directions
((1,1),(1,4),(0,1)) with four admissible values of $t$ can occur.
Together with $u=0$, this yields 53 possible positions.

Let $b(u)=\sum_t\mu_B(u,t)$. The row difference directions in the plane cover
all six, so the sum of $b-2\delta_0$ on each affine line is zero modulo 5 by
(1). Its residue is orthogonal to all monomials of degree at most four, a
15-dimensional space of functions on $\mathbb F_5^2$. The ten-dimensional
orthogonal complement is exactly the polynomials of degree at most three:
products of total degree at most seven sum to zero over the plane.
On the three forbidden lines the residue polynomial has four nonzero roots,
so each line's equation divides it. If nonzero it is a scalar multiple of
their product; on every allowed line its values at the four nonzero points
permute 1,2,3,4 (cubing permutes $\mathbb F_5^\times$). This would account
for at least 30 nonzero-projection indices, while (1) on a forbidden line
requires $b(0)\ge7$. Therefore $b(u)\equiv0\pmod5$ for all nonzero $u$;
at most five such $u$'s occur. At least three must occur to cover all six
projected difference directions.

**Finite step C: exclusion.** For each subset of 3,4,5 projected nonzero
points covering those directions, `core.py` enumerates all modulo-5 solutions
on its (4k+5) possible positions using the fixed-$u$ sums and the 19
direction-plane equations (six in-plane directions and the thirteen
((x,-1)), $x\in X$). These are exactly necessary equations; using only
necessary equations makes the exclusion valid. Add 2 at the actual origin,
take residues $r$ in 0..4, and require
$\max(7,r_0)+\sum_{u\ne0}\max(5,r_u)\le32$, where $r_u$ is the total
at fixed $u$. Distribute the remaining $(32-\sum r)/5$ units of weight 5
over all permitted positions with repetition; discard fewer than nine distinct
points since eight points cannot cover 31 directions. The subset counts for
$k=3,4,5$ are 16,240,792; residue counts 80,6000,639000; feasible weight
checks 16,240,4920; lifts with at least nine points 0,0,16512. None has all 31
directions. Thus the 14-point case is excluded, and statement 2 follows.

## Cardinality bound (statement 1)

Suppose $l\ge26$. Each direction has just 25 parallel lines, so all directions
occur in $\Delta\mathcal B$. Statement 2 and (4) imply that every nonzero
five-index column fiber of a nonzero row point is collinear. Choose three
independent nonzero row points as column coordinates. Each takes at most four
values, and all four-value margins satisfy (3). If exactly one coordinate has
four values, it has at least two five-index fibers; these each contain at most
three distinct points by collinearity and the other coordinates' support.
The other two fibers each have at most nine points, giving $l\le24$.

For any two coordinate marginals $x_i,y_j$ and joint multiplicities $P_{ij}$,
the diagonal-difference summed multiplicities must satisfy (1). If the third
coordinate takes at most $d$ values, the number of points in cell (ij) is
bounded by $c_{ij}=\min(P_{ij},1)$ if $P_{ij}<5$ and either margin is 5;
otherwise by $\min(P_{ij},d)$. This uses collinearity (projection on a
nonconstant linear coordinate is injective).

**Finite step D: pair tables.** When all coordinates take at most three values,
$l\ge26$ forces exactly three, each fiber having at least eight points (other
coordinates give at most nine per fiber); the margin is ((12,10,10)) by (1).
For each choice of two nonzero labels per coordinate, and nonnegative
nonzero-by-nonzero cells $i,j,k,m\le10$, the rest of the $3\times3$ table is
determined by margins. Check difference multiplicities. `tables.cpp`
enumerates 1046 tables, with $\sum\min(P_{ij},3)\le25$. If two coordinates
take four values, there are 28 margins from (3), placing the missing value and
permuting remaining nonzero entries. Enumerate all tables by exhausting
each cell up to the remaining marginals, with last row/column determined.
Among 639164 consistent difference tables none has $\sum c_{ij}\ge26$
for $d=3$, while 5396 do for $d=4$. Thus all three coordinates have four
values, and their three pair tables belong to this retained list.

**Finite step E: triple tables.** Enumerate all three pair tables (P,Q,R)
with exact common marginals, sorting coordinate marginals nondecreasingly
to remove redundant orders. There are 2242580 triples. Bound support by
$\sum_{i,j}\min(c_{ij},\#\{k:Q_{ik}R_{jk}>0\})$ on all three pairs;
24052 triples remain with bound at least 26. For each margin-five fiber,
enumerate its line in the other-coordinate plane (all 30 affine lines);
retain placements matching the two corresponding marginals and not exceeding
the complementary joint table. Take the cellwise minimum over all valid
placements of each fiber, then the cellwise maximum across fibers to obtain
a forced lower array $L_{ijk}$. Reject an empty placement set or negative
residual pair margins (P',Q',R') after subtracting the marginals of $L$.
There remain 16 triples. Their support is at most the minimum across the three
pair sums of
$$
|\operatorname{supp}L|+
\sum_{i,j}\min(P'_{ij},
  \#\{k:L_{ijk}=0, Q'_{ik}R'_{jk}>0\}).
$$
This follows because any additional distinct cell must be absent from $L$ and
have all corresponding residual pair counts positive. The bounds are 18
(eight triples),22 (four),24 (four), by `triples.cpp`. A second check using
explicit compatible fiber-line choices (`crosscheck.py`) yields 48 consistent
placements with bound at most 22 for the retained configurations. These
restricted intermediate estimates are not unrestricted bounds of 22 or 24.
All possibilities contradict $l\ge26$. Transpose to prove $h\le25$.

## Reproducibility and limits

The accompanying [certificate archive](BH32_RANK3_CERTIFICATES.zip) contains the eight verification sources,
two fixed finite data files and replay logs. Run `bash run.sh` with C++17,
Python 3, NumPy and gzip; assertions must remain enabled. Both residue lists
and the pair array are checked byte for byte, and both triple methods exhaust
their stated necessary constraints. A fresh replay reproduced the reference
log exactly. The proof depends on exact finite enumeration, not a floating
search or formal verification of the entire argument. No prior directly
matching published rank-three point bound was located in the bounded search.
Global priority and equality cases remain open. Do not classify any additional
ordinary BH phase parameter as excluded on this basis alone.
