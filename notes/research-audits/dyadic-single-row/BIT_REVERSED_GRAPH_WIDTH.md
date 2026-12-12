# Exact cut widths and first-shell counts for a unary dyadic graph

Alexander Kolpakov

Let \(Q=2^k\ge2\), \(n\ge2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and \(\Gamma=\{(x,e)\in R^2:e=Hx\bmod Q\}\). Use squared coefficient norm. Pair an input residue class and an output residue class at every node of a bit-reversed coefficient tree. Each node splits both classes into their two children and can pair these children in either order. The method below selects an optimal pairing and computes the exact squared minimum, one witness, and the number of first-shell signed-rotation orbits modulo any supplied \(2^b\).

## Cut group and optimal alignment

At depth \(g=2^j\) write \(m=n/g\), \(Y=X^g\), \(S=\mathbb Z[Y]/(Y^m+1)\), \(H=\sum_{t<g}X^tH_t(Y)\). A node contains input sites \(i=a\bmod g\) and output sites \(i=c\bmod g\); put \(\delta=c-a\bmod g\). Define
\[
 \ell_g(\delta)=km-\min\bigl(\{km\}\cup\{v_{1-Y}(H_t):t\ne\delta\}\bigr).
\]
Use \(v(0)=+\infty\). The exact number of algebraic separator states is \(2^{2\ell_g(\delta)}\).

Indeed, split the congruence into matching the contributions from inside and outside the node. A completable state is freely specified by two labels: the outside-output contribution of the inside inputs and the inside-output contribution of the outside inputs. Given any pair of such labels, choose inputs on both sides realizing them, then take \(e=Hx\bmod Q\). The first cross map on \(S/QS\) is a column with entries the \(H_t,\ t\ne\delta\), up to permutations and powers of the unit \(Y\) from wraps. The opposite map is a row with the same list up to units. As \(QS=(1-Y)^{km}S\), this quotient is a finite chain ring. The row image is the ideal of its least-valuation entry. The column kernel is the annihilator of that ideal. Both images have order \(2^{\ell_g(\delta)}\). This also works at \(m=1\), where \(Y=-1\).

For computation, a nonzero residue polynomial \(f\) has \(v_{1-Y}(f)=ms+u\), where \(s\) is the least ordinary two-adic valuation of a coefficient and \(u<m\) is the multiplicity of \(1\) as a root of \((2^{-s}f)\bmod2\). This follows from \((1-Y)^mS=2S\) and reduction modulo \(2\). All truncated valuations use polynomial bit work.

The best possible maximum of the half-logarithmic widths over **all nested pairings described above** is
\[
                 L=\min_{0\le d<n}\ \max_{g\mid n}\ell_g(d\bmod g).
\]
A global shift by \(d\) realizes every candidate. Conversely, follow any path in a given pairing to singleton indices \(i,i'\). At each of its nodes the relative offset equals \(i'-i\bmod g\). The global shift by \(i'-i\) reproduces this path's widths at every node of the corresponding depth. Its maximum is therefore no larger than the original tree's maximum. Scanning the \(n\) shifts prices acquisition.

## Cost and multiplicity at the unknown minimum

On the chosen tree use the additive syndrome \(e-Hx\bmod Q\). At each edge enumerate the intersection of the two syndrome images, by integer normal form. At an internal node two child states add to the parent state in this common group. Keep a nonzero flag, least attainable squared cost, witness, and count of ties in each entry. Counts add over alternatives and multiply over independent children. Every word sets all its states and flags uniquely. At a leaf the two physical integers of a prescribed state form an affine lattice with computable basis. Find their closest representative to zero. All equal nearest representatives are recovered by solving CVP in each class modulo twice its direction lattice: two distinct ties in one class would have a strictly closer feasible midpoint. If zero is present and the flag requests a nonzero word, find the shortest nonzero length first and recover all ties by CVP modulo three times the direction lattice. Its spacing exceeds the diameter of the shortest shell. These leaf solves have dimension two. [Site transitions and infinite-alphabet leaves](DYADIC_PHASE_SYNDROME_SELECTION.md) · [Rational-Gram CVP cost](PHYSICAL_GLUE_TREE_COST.md)

Each edge has at most \(2^{2L}\) states, hence even enumeration of all state triples costs \(n2^{6L}\operatorname{poly}(\beta,b)\), where \(\beta\) is written input length. Store counts modulo \(2^b(2n)\). The root's nonzero optimum is the true first grade. Every nonzero word has \(2n\) distinct simultaneous signed rotations, so divide its reduced count by \(2n\) to obtain the requested bits. Cancellation in the reported bits cannot affect the optimum or its backpointer. A full prefix through \(C\mu(\Gamma)\), for fixed \(C\), is also listable by the earlier checkpoint method at cost \(2^{O_C(\log n+L)}\operatorname{poly}(\beta)\). [Near-minimum lists on a glue tree](DYADIC_TOWER_COARSE_TRELLIS_LIST.md)

There is a useful implication for the alternative block search. If \(m>L\), every off-residue polynomial satisfies \(v_{1-Y}(H_t)>(k-1)m\), hence all its coefficients are divisible by \(Q/2\). For \(L<n\) take the smallest dyadic \(m>L\); this gives \(m\le2\max(1,L)\). Thus after the chosen monomial shift the multiplier modulo \(Q/2\) belongs to the degree-\(m\) subring. For \(L\ge n\) take the full ring. The one-arbitrary-upper-bit search then needs at most four occupied coarse blocks at the physical first grade. This establishes the implication from small bit-reversed width, including when \(Q/2=1\). [Coarse block support algorithm](DYADIC_PHASE_SYNDROME_SELECTION.md)

## Scope of finite Fourier changes

Across any such physical cut the uniform finite graph state has exactly \(2^{2\ell_g(\delta)}\) equal nonzero Schmidt coefficients up to their common normalization. Its support is the disjoint union of one complete rectangle per separator label, with uniform row and column coset sizes. Local unitary basis changes preserve this rank. More generally a Clifford for ordinary \(\mathbb Z/Q\) qudits preserving the ambient zero and unit energy spaces fixes the unique vacuum up to phase. It therefore normalizes the diagonal Pauli subgroup and permutes its joint eigenbasis by a linear label map. Unit energy forces each column to be a signed coordinate vector. The remaining phases, even if coupled across the cut, leave every rectangle nonempty and cannot reduce the rank below their number. This concerns the stated physical observable. A transform that changes how grade is measured requires a separate contraction cost.
