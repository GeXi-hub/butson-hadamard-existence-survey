# Classical existence tools (background, not original contributions)

- Fourier: $BH(n,n)$ for every $n\ge 1$; $BH(n,s)$ when $n\mid s$.
- Phase inclusion: $BH(n,l)\Rightarrow BH(n,s)$ for $l\mid s$.
- Tensor product: $BH(n,l)$ and $BH(m,s)$ imply $BH(nm,\operatorname{lcm}(l,s))$.
- Finite additive character: $BH(p^e,p)$ for prime $p$ and $e\ge1$. Index matrix $E_{x,y}=x\cdot y$ over $\mathbb F_p^e$. Nonzero differences are nontrivial characters, whose full sums vanish.
- For prime phase $p$, $BH(N,p)$ with $N>1$ is equivalent to $GH(N;C_p)$; the cyclotomic polynomial $1+X+\cdots+X^{p-1}$ makes balanced row differences equivalent to a zero root sum. In particular $p\mid N$.
- Broader GH fixed-index, Paley-section and asymptotic methods are indexed in [sources.csv](sources.csv). Their original hypotheses and all overlap statuses need independent bibliographic checking.

Proofs of the first three assertions are directly by character summation, root inclusion and $(A\otimes B)(A\otimes B)^*=AA^*\otimes BB^*$. This section is intentionally a short baseline, not a comprehensive existence table.

- Group quotient: a surjection G → K takes GH(N;G) to GH(N;K) because each row-difference fiber has |G|/|K| elements. In particular Dawson (1985), https://doi.org/10.1016/0378-3758(85)90030-8, gives GH(324;EA(81)), yielding GH(324;EA(27)) and then BH(324,3).
