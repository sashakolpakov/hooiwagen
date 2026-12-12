# Two Gram presentations of one hidden Construction A lattice

The two-input search-isometry theorem in the working paper passes the
proof audit for every supplied prime and every common positive rational
squared scale. The inputs may undergo arbitrary basis changes subject to
the stated bit bound. Randomness of the planted code is used only in
the running-time average. Every returned matrix is verified and each
promised input has finite expected running time.
[Working paper, sections 3–4](../manuscripts/hidden-code-lattices/shortest-vectors-without-the-coordinates.tex)

## Unknown scale, hull dimension, and the transported cube

Write \(s=\operatorname{cont}(G_1)\), the positive generator of the
additive subgroup spanned by its entries. Integral unimodular congruence
preserves \(s\). If \(c\) is the true squared scale, the native lift is
integral and contains each \(pe_i\). Thus \(s/c\) is an integer
dividing \(p^2\). Interleave the three *entire* search procedures for
\(c=s,s/p,s/p^2\). A branch producing a source cube proceeds with
the same scale on the target. This gives constant scheduling overhead
on the successful branch even if a different branch produces a cube
first and never finds a matching target.

In the metric \(G/c\), let \(M=L+pL^\vee\). Then
\(pM^\vee=pL^\vee\cap L\). On the planted branch \(M\) is the lift
of \(H^\perp\), where \(H=C\cap C^\perp\). In particular
\(M^\vee/M\) has order \(p^{2h}\), exponent dividing \(p\), and a
nondegenerate symmetric form \(p\langle\cdot,\cdot\rangle\bmod p\).
The integer \(h\) is computed directly from the discriminant group.
Its totally isotropic \(h\)-spaces index all integral unimodular
candidates \(M\subseteq A\subseteq M^\vee\). Such a candidate
automatically satisfies \(pA\subseteq L\subseteq A\); testing the
inclusions is also a valid certificate. An orthonormal basis certifies
that a candidate is a cube. In each such cube the recovered code has
hull dimension \(h\), since its hull perpendicular lifts to the same
\(M\) and \([A:M]=p^h\).

Fix any verified source cube \(A_1\) on the true branch. A promised
isometry \(\phi\) sends \(M_1\) and its dual onto \(M_2\) and its dual.
Hence \(\phi A_1\) is among the target candidates. Its coordinates from
*any* verified orthonormal basis differ from the transported basis by
a signed permutation. This handles different presentations of the same
lattice even when the recovered source cube differs from the planted one.

## The signed equivalence and success probability

Taking an information set \(S\) of the source hull gives
\(C=H\oplus D\), where \(D\) denotes the words vanishing on \(S\).
Duplicating the entries of \(S\) changes the restricted form on \(H\)
to a nondegenerate full coordinate dot product; the old form on \(D\)
is nondegenerate and the cross term stays zero. Thus an LCD projector
exists in all characteristics. Join the two signs of each coordinate
with the common distinguished antipodal edge color, distinguish
original and copied positions by vertex color, and constrain each
copied coordinate to use the same orientation as its original.
The colored projector then admits precisely the signed equivalences
respecting the chosen duplication. In characteristic two arbitrary
signs induce the same code map and valid integral sign choices. Each
isomorphism restricts to a signed equivalence of the original codes.
For every genuine equivalence one choice of target set is its image of
\(S\). Field labels can be jointly relabeled by polynomially many
colors. [Earlier LCD projector and shortening](https://arxiv.org/abs/1905.00073)

After verified preprocessing, the number of target candidates is at
most \(K=\prod_{i=1}^h(1+p^i)\). Their recursive unranking uses a fixed
hyperbolic decomposition, linear algebra, and mixed-radix digits with
\(O(h^2\log p)\) bits. Odd characteristic uses \(1+p^{j-1}\) lifts at
level \(j\), while alternating characteristic two uses \(1+2^j\);
the nonalternating binary case reduces by the characteristic vector.
In preprocessing, sampling one variable on the indicated odd conic
has success probability at least \((p-1)/(2p)\). This permits all
randomized field square-root and decomposition work to be performed
outside the reversible candidate oracle.

Pad the *joint* candidate and subset index range to one power of two.
A genuine target cube then costs a probability factor of at most
\(2K\binom Nh\) for one specified subset. Conditional on this cube,
cutting off cube recognition at twice its uniform expected time
succeeds with probability at least one half. The returned basis
can be random. For each such basis at least one subset works, and
the recognition does not inspect the subset. Averaging over that
basis yields a lower bound of \(1/(4K\binom Nh)\) on acceptance.
Finite truncation, preservation of random choices and deferred
measurements give a bounded trial and its inverse. Amplification with
unknown success probability costs \(O(\sqrt{K\binom Nh})\) expected
trials. Including cube recognition, this gives a bound of
\(\sqrt{K\binom Nh}\exp((\log(2N))^{O(1)})\operatorname{poly}(S+\log p)\)
on every promised input, averaging over the algorithm's randomness.
The output must satisfy the exact original Gram congruence and
have integer entries and determinant of absolute value one.
[Cube theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf)
· [Amplitude amplification](https://doi.org/10.1090/conm/305/05215)

## Classical verification, the ensemble, and scope

In an integral candidate \(A\), every unit occurs in a nonzero class
modulo \(2A\). Any two units in the same class are antipodes or equal:
otherwise both half-sum and half-difference are nonzero integral
lattice vectors and their squared norms add to one. Thus one exact
CVP solution per nonzero class, retaining both signs if it is a unit,
recovers the complete unit shell. Distinct antipodal pairs are
orthogonal by integrality and Cauchy–Schwarz. Exactly \(N\) such pairs
in a unimodular candidate give a cube basis. There are at most
\(2K\) candidates across the two lists on the true branch, processed
successively. The \(2^N\) CVPs, all target subsets and quasipolynomial
graph tests cost \(2^{O(N)}\operatorname{poly}(S+\log p)\) per candidate.
[Exact CVP](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

The classical algorithm can be deterministic. For odd \(p\) tabulate
all squares and one square root per residue. In dimension at least
three the conic used by the paper has a solution; scanning one
variable and looking up the other finds one in \(O(p)\) field
operations. The same table tests splitness in dimension two. All
later candidate lifts use deterministic linear algebra. This replaces
the randomized preprocessing at additive cost
\(O(p)\operatorname{poly}(N+\log p)\) on a branch with \(h>0\);
there \(p\le K\). At \(h=0\) the candidate list is a singleton
and no square table is needed. The binary branch already uses only
linear algebra. The resulting deterministic individual bound is
\(K\,2^{O(N)}\operatorname{poly}(S+\log p)\), also after interleaving
the three scales. Its average is over the input code alone.

For a uniform \(k\)-space the paper counts pairs
\(U\subseteq C\subseteq U^\perp\) with \(U\) totally isotropic of
dimension \(t\). The uniform bound is
\(\Pr(h\ge t)=O(p^{-t(t+1)/2})\). In odd characteristic the corrections
from the successive quotient dimensions multiply to at most
\(\exp(\sum_{j\ge1}(p-1)p^{-j})=e\). In characteristic two the
subspaces containing the all-ones vector contribute with an additional
exponent \(2t-N\le0\). Consequently \(\mathbb E K=O(N+1)\);
on the quantum side, \(\sqrt{\binom Nt}\le N^{t/2}\) and completing the
square in the tail sum gives at most
\(O((N+1)\exp((\log N)^2/(4\log p)))\).

This proves the classical \(2^{O(N)}\) Las Vegas average and the quantum
quasipolynomial average, up to polynomial presentation-bit factors.
The sample is one uniform code shared by the two presentations.
Biasse, Hostetler and Jaindungarwal's Corollary 4 gives the Monte
Carlo bound for precisely this ensemble, and their section 7 explicitly
asks for a Las Vegas algorithm with single-exponential average time.
The comparisons concern the ordinary search-isometry output. Any
integral isometry between the given Grams suffices. [SAC 2026, Corollary 4 and section 7](https://sacworkshop.org/SAC26/preproceedings/SAC2026_1-final42.pdf#page=20)

For a trivial-hull Construction A source, Galactic Corollary 42.6(a)
already supplies quantum quasipolynomial isometry search with a
one-sided decision guarantee against an arbitrary second positive
Gram, given the modulus. The present search result extends the
average bound over the full uniform code ensemble, including its
nontrivial-hull members. A positive answer is verified on every
promised input. The common-lift promise does not require a terminating
negative certificate. [Galactic Corollary 42.6(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L533)

The manuscript additionally handles an omitted prime for the quantum
theorem. Its determinant power test recovers \(p\) when the normalized
determinant exceeds one. When it equals one, the native lattice is a
cube up to scale, or the hidden code is self-dual and \(h=N/2\).
This dichotomy also yields the classical extension if desired: on the
determinant-one branch interleave the classical unit test on both
Grams with general lattice isometry in \(N^{O(N)}\operatorname{poly}(S)\).
Cubes cost \(2^{O(N)}\); in the remaining case the general bound is
at most \(K_p(N/2)2^{O(N)}\operatorname{poly}(S)\). The same average
therefore holds without knowing \(p\). [General rank-sensitive isometry algorithm](https://arxiv.org/abs/1311.0366)

## Exact finite replay

The command \(\texttt{gp -q experiments/hidden\_hull\_isometry.gp}\)
finished with exit code zero in the independent audit.

| Instance | Compatible cubes at planted scale, source / target | Result |
|---|---|---|
| Binary \(N=4,\ h=1\) | 3 / 3 | Accepted at alternate valid scale \(22/13\); planted scale \(11/13\). |
| Ternary \(N=8,\ h=2\) | 8 / 8 | First target accepted, at planted scale \(4/5\). |
| Ternary \(N=16,\ h=4\) | 2 / 2 | First target rejected, second accepted with determinant \(-1\). |
| Binary \(N=4\), equal-determinant negative control | — | The binary and ternary branch search returned no isometry. |

The dimension-16 case distinguishes the two signed codes by counting
coordinates avoided by all words of weights five and six. The counts
are one and zero. Trying a single arbitrary cube on each input can
therefore miss a genuine isometry. The replay enumerates small ambient
unit frames and backtracks over signed permutations. These classical
substitutes exercise scale selection, compatible-cube mismatch and the
exact Gram certificate. They do not implement random-access isotropic
indexing, colored graph isomorphism or quantum amplitude amplification.
The four fixtures provide no timing estimate for the uniform ensemble.
[Exact replay](../code/experiments/hidden_hull_isometry.gp)
