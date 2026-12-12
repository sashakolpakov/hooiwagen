# Deterministic marked chart recovery after two arbitrary shear passes

Let D=rn and let J₀,J be integral actions of the power-of-two cyclotomic ring of degree n, each of module rank r. Write K for its fraction field. A basis change S takes written coordinates to reference coordinates, so J₀S=SJ. A shear pass visits every ordinary column exactly once, adding a signed copy of any other current column to the column visited. Visit orders, sources and signs may be adversarial.

**Chart theorem.** From J₀ and J alone, a deterministic classical algorithm produces a list containing every integral unimodular intertwiner S expressible by two shear passes. Its size and work are bounded by \(D^{O(r^2\log(2D))}\operatorname{poly}(\beta)\), where β is the written bit length. Unknown signed permutations before, between or after the passes are allowed. Additional intertwiners can appear. The theorem applies to nonfree modules when the reference marking is supplied.

**Exact SVP consequence.** For an integral systematic code lattice of modulus m over these rings, the algorithm returns the complete shortest shell from the written Gram and scalar action in \(D^{O(r^2\log(2D)+m^2)}\operatorname{poly}(\beta,\log(m+1))\) time. The hidden graph matrix, its lift, its modulus and the two passes may all be unknown. This is a worst-case quasipolynomial bound for polylogarithmic rank and modulus under the two-pass promise. It includes examples with no sparsely written vector on either physical coordinate line. [Graph model](MULTITRACK_SHEAR_GRAPH_SVP.md) · [Dense-lane example](TWO_PASS_LANE_SUPPORT.md)

## Short vectors in both systems of coordinates

Write S=S₁S₂ and A=S₁, B=S₂⁻¹. A middle vector v has reference coordinates Av and written coordinates Bv. We will find more than D−n ordinary independent v for which both endpoint one-norms are O(r log(2D)). Their physical energies can be large.

If source i of target j was visited earlier in the first pass, column Aⱼ equals eⱼ±Aᵢ. Otherwise it equals eⱼ±eᵢ. The nonterminal pointers follow strictly decreasing visit times. On the inverse side B, apply the inverse matrices to each unit vector in chronological order. A later source gives Bⱼ=eⱼ±Bᵢ, and an earlier source gives Bⱼ=eⱼ±eᵢ. Here the pointers follow strictly increasing times. Each side is a rooted forest with at most two coordinate terms in any terminal expression.

Set L=24r. In each forest choose a least-populated residue of depth modulo L and cut all vertices at that residue. Each side has at most floor(D/L) cuts. From each j, stop following its path at the first cut or at the terminal. We obtain Aⱼ=aⱼ plus a signed suffix Aₚ, and Bⱼ=bⱼ plus a signed suffix B_q. Each suffix may be absent, and the prefixes aⱼ,bⱼ have one-norm at most L+2. Build an integer matrix recording these signed suffix coefficients, with separate cut rows for each side. It has V≤2D/L rows, D columns, and at most two entries per column. An integer relation c on these columns cancels all suffixes, giving
\[
 \|Ac\|_1,\ \|Bc\|_1\le(L+2)\|c\|_1.
\]
Signed permutations preserve these bounds and can be moved across a pass by relabeling its indices and signs.

## Finding enough short relations

Zero columns give unit relations. For each one-entry column append a second entry in the same new dummy row. Relations of the augmented matrix remain valid for the initial matrix. Interpret nonzero columns as edges on at most V+1 vertices with a sign at each end. Graphs may have parallel edges.

While more than 3(V+1) edges remain, temporarily peel vertices of degree at most three. A nonempty core of minimum degree four remains, since peeling removes at most three edges per vertex. Set \(b=2+\lceil\log_2(2D+1)\rceil\). A breadth-first ball of radius b in the core contains two distinct non-tree edges. Otherwise let Nⱼ be the sizes of its levels and let dⱼ count endpoint incidences at level j of the at most one extra edge. Even at minimum degree three, N₁≥3−d₀ and Nⱼ₊₁≥2Nⱼ−dⱼ at internal levels. Since the dⱼ sum to at most two, N_b≥2^(b−1), exceeding the number of nonisolated vertices.

For each of the two non-tree edges, walk from the root down the tree to its first endpoint, cross it, and return to the root along the other endpoint's tree path. Assign coefficients ±1 to successive traversals to cancel both incidences at each internal visit. Each walk has residual zero or ±2 only at the root. If neither walk already gives a relation, add or subtract them to cancel the two residuals. The relation is nonzero because each walk uses its own non-tree edge once and omits the other's. Its one-norm is at most 4b+2. Delete one supported pivot edge from the full current graph, restoring all other temporarily peeled edges. Successive relations are independent by the deleted pivots. This produces at least D−3(V+1) relations including the zero columns. The use of a short graph cycle to cancel two streams has a close precedent in the worst-case interleaver bounds for turbo codes. The marked argument also needs short integral coefficients and enough independent relations to recover the entire basis change. The signed-graph circuit description is classical. [Breiling](https://doi.org/10.1109/TIT.2004.831763) · [Bazzi, Mahdian and Spielman, Section II-B](https://cs.yale.edu/homes/spielman/Research/tc.pdf#page=4) · [Prior and scope audit](research-audits/two-pass-chart/PRIOR_AND_SCOPE.md) [Zaslavsky, *Biased graphs II*](https://www.sciencedirect.com/science/article/pii/0095895691900055)

When D<L, choose empty cut sets and use all unit relations. Otherwise n≥24, so 3(V+1)≤n/4+3<n. Hence more than D−n matched pairs are ordinary linearly independent. A proper K-subspace has ordinary dimension at most D−n. Some r matched pairs are therefore K-independent.

## Recovering and checking the chart

Put H=(L+2)(4b+2). Enumerate pairs (w,u) of nonzero integer vectors of one-norm at most H in the respective written and reference coordinates. For each r-tuple form the ordinary square matrices
\[
 W=[J^k w_i]_{i,k},\qquad U=[J_0^k u_i]_{i,k},\qquad 0\le k<n .
\]
Reject singular matrices. Check that S′=UW⁻¹ is integral unimodular and satisfies J₀S′=S′J. Each true two-pass transporter has a tuple with uᵢ=Swᵢ; processing that tuple returns S itself. The description of each endpoint takes at most H signed coordinate slots. Thus all tuples, including rejected ones, take the claimed cost. Exact matrix operations have polynomial bit complexity, and the symbolic rotations require just n successive applications. The middle bases and forests never enter this search.

In a candidate systematic chart compute G′=S′⁻ᵀGS′⁻¹. Test each possible split of r tracks into s input and t output tracks. The bottom-right block must equal mI at an integer m≥2, which determines m. The bottom-left block F must commute with the two standard shifts in the appropriate rectangular sense. Test mG′₁₁=I+FᵀF. Together the block identities verify the entire Gram of the numerator map (a,b)↦(a,Fa+mb) in the coefficient metric divided by m. Enumerate all numerator pairs through squared coefficient norm m², check the congruences and convert the answers to written coordinates. The graph contains coordinate axes at physical squared norm m, so this ball contains the entire first shell. With unknown modulus, collect and verify candidate charts first and use one with the least passing modulus. This keeps the final enumeration within the promised bound even if a false candidate describes a valid chart at a much larger modulus.

## Exact checks

The forest replay uses the known passes to construct and verify witnesses. On the two-pass degree-128 example it found 235 independent pairs in ordinary dimension 256. The largest native and written endpoint one-norms were 67 and 96. A separate test includes many paths terminating at the same index. The blind solver uses only the two markings and the Gram. Its finite cap was smaller than the proof bound. Three ordinary dimension-four inputs yielded complete signed shells, verified by exact independent enumeration. In two cases every tested tuple at caps one and two failed before cap three succeeded. An alternative valid graph at modulus three described one planted modulus-two lattice. [Forest witness replay](../code/research-audits/two-pass-chart/forest_witnesses.py) · [Blind solver result](../code/research-audits/two-pass-chart/blind/results.json)

The running-time assertion concerns two arbitrary passes relative to a supplied reference scalar action, or to the fixed systematic graph action. Allowing an unrestricted presentation, or optimizing a general invariant metric after transporting it to a chart, still requires additional results.
