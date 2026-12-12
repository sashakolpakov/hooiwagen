# Recovering conductor targets from failed lower-grade queries

On the degree-128 native lattice with $p=5233184513$ and $\omega=3567123032$, Boolean half-lattice queries through squared energy three suffice to certify the original minimum seven and recover all 2,560 shortest vectors. The computation covers every grade through seven. It constructs the set of prospective left labels from the input, uses 2,216,702 Boolean queries to select the right supports, and tests ten support tuples in the original coordinates. This is a finite selector with a small energy cutoff. The cutoff matters to the cost of constructing its lower-grade tables.

## Support constraints from deletion

Put $n=2m$, $\eta=\omega^2$, and write $x=a+Xb$ over $\mathbb Z[Y]/(Y^m+1)$, $Y=X^2$. A signed site $+j$ or $-j$ denotes a physical unit coefficient with label $\pm\eta^j\bmod p$. For a set $U$ of signed sites write $h(U)$ for its label sum.

Suppose the requested right word has $e$ distinct unit sites and right label $r$. Choose $1\le k\le e$. For every $k$-subset $U$ of a genuine signed support $S$, the remaining $e-k$ distinct unit sites have label $r-h(U)$. A negative lower-grade answer rules out **every support containing that $U$**. Retain the $k$-subsets whose tests pass as edges of a hypergraph on signed sites. One may use any sound emptiness certificate in this step. False positives can increase the subsequent work.

Each vertex of a genuine $S$ belongs to at least $\binom{e-1}{k-1}$ edges inside $S$. Repeatedly delete vertices below that degree and their incident edges. Every genuine support survives. For $k\ge2$, all its vertices also belong to one component of the surviving edges since each pair of vertices of $S$ lies in a common $k$-subset. For $k=1$ use the entire set of surviving vertices. Enumerate $e$-subsets in the resulting components, require distinct physical sites, check all their $k$-edges and verify their actual right residue. If the component sizes are $v_i$, the number of proposed tuples is at most $\sum_i\binom{v_i}{e}$. For example, a bound $v_i\le e+O(\log^c n)$ makes this part quasipolynomial even at linear $e$. The cost also includes the candidate labels and all tested deletion subsets.

At zero target a coordinate restriction suppresses spurious edges. Fix one deleted site to positive at site zero by rotating the right word by a signed power of $Y$. Its complement must have coefficient zero at site zero. Query the lower table restricted to that condition, then insert every signed rotation of each passing edge. This recovers every genuine edge at target zero. It also removes the automatic positive from the complement $-U$ when its grade agrees with the deletion grade. With a nonzero left arm of label zero, the full rotation of the edges is still valid because only the right residue enters this test.

## A complete search through seven

Try $q(a)=0,1,2,3$, using every signed-rotation orbit of physical left words at that grade. Trying only $q(a)\le q(b)$ suffices since multiplication by $X$ interchanges the two energies. Set $r=-a(\eta)/\omega\bmod p$. The lower tables store Boolean membership at each exact unit grade from zero through three, with and without the coordinate-zero restriction. The left orbits are computed from signed physical sites, so their construction also works when distinct short words have equal residues.

For each possible right energy $e$ from $q(a)$ through $7-q(a)$ there are two cases.

* With unit digits only, use $k=\max(1,e-3)$, with zero energy handled directly. Every membership query then has grade at most three. For $e=7$, the left arm is zero, so the only size-four deletion list needed has a pinned positive site.
* A nonunit digit through seven must be a single signed two. Test every signed position $j$ for that digit. Subtract its actual field label from $r$, and query the remaining $e-4$ unit sites. On a positive answer recover all their supports by the same procedure, exclude the occupied double site, and check the original word.

The cases exhaust the integral coefficient ball at the trial cap. Resolve $q(a)=q(b)$ duplicates and signed rotations by comparing the original physical words.

| Degree-128 work | Count |
| --- | ---: |
| Lower unit words and distinct lower residues | 341,505 each |
| Left physical orbit counts by grades 0, 1, 2, 3 | 1, 1, 63, 2,604 |
| Ordinary unit queries returning no / yes | 1,540,652 / 84 |
| Coordinate-zero queries returning no / yes | 325,630 / 0 |
| Double-digit queries returning no / yes | 350,336 / 0 |
| Total queries and negative answers | 2,216,702 and 2,216,618 |
| Nonempty support graphs | 9 |
| Support tuples after taking components | 10 |
| Original rotation orbits of energy below 7 | 0 |
| Original rotation orbits of energy 7 | 10 |

The $(3,4)$ split illustrates the selection. Across 2,604 proposed left labels there are 333,312 potential right signed sites. The tests exclude 333,288. Exactly six labels retain four sites each and determine their opposite words. The $(2,5)$ split gives two more orbits. In the $(1,6)$ split one hypergraph has 12 vertices distributed over two six-vertex components, giving the last two orbits. Every resulting orbit has 256 distinct physical words. The procedure receives no target residue, minimizing word, or split as an input.

At $(n,p,\omega)=(8,337,191)$ the double-digit branch is necessary. It recovers the energy-six orbit with split $(1,5)$ and an energy-seven orbit with split $(2,5)$. The unit branch recovers another energy-seven orbit with split $(3,4)$. An independent exhaustive search of the original eight-dimensional ball matches all 48 nonzero physical words through seven. A second control at $(8,17,3)$ has 65 lower half-words but only 17 lower residues; the independent ball again matches exactly, with 720 nonzero physical words. Run `python3 experiments/deleted_half_supports.py`. The replay uses only the Python standard library. [Standalone replay](../code/experiments/deleted_half_supports.py)

## A light-fiber guarantee for arbitrary integer digits

There is a separate reduction for one named half residue $r$ and one exact grade $0<e\le\mu/2$, where $\mu$ is the squared native minimum. Let $X$ be its set of half-lifts of squared energy $e$. Distinct $x,y\in X$ differ by a nonzero pure native word, so $\|x-y\|^2\ge\mu$. Their inner product is nonpositive. The Gram matrix $G$ of the normalized vectors therefore has diagonal one and off-diagonal entries in $[-1,0]$. For $N=|X|$,
$$
 \operatorname{tr}(G^2)\le 2N-\mathbf 1^\mathsf T G\mathbf 1\le2N,
 \qquad
 N^2\le m\,\operatorname{tr}(G^2).
$$
In particular $N\le2m$.

For fixed $x\in X$, write $W(x,y)=\sum_{i:x_i=y_i\ne0}x_i^2$. Deleting all these common coordinates leaves
$$
 \mu\le\|x-y\|^2\le 2(2e-2W(x,y)),\qquad W(x,y)\le e/2 .
$$
Choose $k=\lceil\log_2(2m)\rceil+1$. Draw $k$ exact nonzero coordinate marks from $x$, sampling site $i$ independently with probability $x_i^2/e$. For each competitor the probability of agreeing on every mark is at most $2^{-k}$. A union bound gives a set of at most $k$ marks isolating $x$. Pad with new nonzero sites of $x$ up to $k$ distinct marks or until its support is exhausted. The marked cost is then at least $\min(k,e)$.

Enumerate every such assignment $D$ of at most $k$ nonzero digits in $[-\lfloor\sqrt e\rfloor,\lfloor\sqrt e\rfloor]$, skipping those with marked cost outside $[\min(k,e),e]$. Test the exact remaining grade in the shifted residue with every marked site forbidden. On a positive answer, test each additional nonzero digit at every unmarked site by the same lower-grade operation. An isolated assignment has exactly the nonzero answers needed to reconstruct its entire lift. If there are conflicting values or the union of the nonzero answers has incorrect energy, skip that assignment. Verify every returned word directly.

This recovers all lifts of the named light fiber with $(1+2m\lfloor\sqrt e\rfloor)^{O(\log(2m))}$ Boolean calls, each at grade at most $e-\min(k,e)$ with at most $k+1$ forbidden physical sites. No counts or positive predecessor witnesses are needed. At growing grade, independently pricing all the necessary punctured lower-grade decisions and acquiring the initial set of target labels at quasipolynomial total cost remain open.

Cluster deletions on the signed cyclic support also give an energy cut when every tested cluster fails. A degree-64 input has a complete minimum-ten certificate using this rule. [Signed cluster successor](SIGNED_CLUSTER_NATIVE_SUCCESSOR.md)
