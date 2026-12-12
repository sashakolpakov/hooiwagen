# Exact coefficient-tree search with an output-sensitive state bound

This gives an exact classical algorithm whose cost depends on the number of
short **boundary cosets**, rather than the product of gluing indices along a
tower. It applies to arbitrary full lattices stable under the signed scalar
rotation, including nonfree modules. The resulting width is not uniformly
quasipolynomial; the examples below distinguish this parameterized theorem
from the full exact-SVP target.

## Starting interface and states

Let \(\Lambda\subseteq\mathbb Z^{rn}\) have full rank, with the coefficient
Euclidean norm, and be invariant under the negacyclic shift on each of its
\(r\) coefficient strings. Here \(n\) is a power of two and \(r\) is fixed.
Rational coefficient lattices can first be multiplied by a common denominator.
All energies are then integers. Write \(S\) for the full input bit length.

The width below is measured on the actual coefficient submodule produced
by the [integer-gap reduction](COEFFICIENT_REDUCTION.md). For example, if an original
integral form \(q\), with known minimum upper bound \(U_0\), is replaced by
\((1-\epsilon)q\le\widetilde q\le(1+\epsilon)q\), with
\(\epsilon\le1/[4(U_0+1)]\), every exact \(\widetilde q\)-minimizer is an
original \(q\)-minimizer. Such a normalization does not itself bound the state
width, nor preserve it under arbitrary choices of coordinates.

Partition coordinate exponents by their residues modulo \(2^t\), retaining
all \(r\) strings in each block. This is a binary tree with \(n\) leaves,
each of dimension \(r\). For a block \(B\), define its projection and
shortening lattices
\[
 P_B=\operatorname{proj}_B\Lambda,\qquad
 C_B=\Lambda\cap\mathbb Q^B,\qquad G_B=P_B/C_B.
\]
The shortening is identified with its coordinates in \(B\). Both lattices
have full rank \(|B|\), and \(G_B\) is finite. Integer kernels, HNF and SNF
construct their bases, quotient labels and membership maps in polynomial bit
complexity. No module basis over the cyclotomic ring is assumed.

The signed rotation identifies sibling projection/shortening pairs
isometrically. More generally all blocks at one level have transported copies
of the same table. One representative per level suffices; alternatively the
whole \(O(n)\)-node tree gives the same polynomial prefactor.

For a state \(s\in G_B\), store
\[
 e_B(s)=\min_{x\in s+C_B}\|x\|^2,
 \qquad e_B^+(s)=\min_{\substack{x\in s+C_B\\x\ne0}}\|x\|^2.
\]
Store witnesses or backpointers as well. Only the zero state needs two
different entries: for every other state, \(e_B^+=e_B\).

## Exact gluing recurrence

For \(B=B_0\sqcup B_1\), put \(D_B=C_{B_0}\oplus C_{B_1}\). There are
explicit finite subgroup inclusions
\[
 H_B=C_B/D_B\ \subseteq\ K_B=P_B/D_B
       \ \subseteq\ G_{B_0}\oplus G_{B_1},
 \qquad K_B/H_B\simeq G_B.
\]
Thus enumerate each compatible child-state pair once, compute its parent
label, and update that label with
\[
 e_0(s_0)+e_1(s_1),\qquad
 \min\{e_0^+(s_0)+e_1(s_1),\ e_0(s_0)+e_1^+(s_1)\}.          \tag{1}
\]
Compatibility is an exact membership test in \(P_B\) on concatenated child
representatives. Changing a representative by a child shortening does not
change compatibility or the parent label, so independent child minimizers
combine correctly. Disjoint coordinate support makes both energy additivity
and the nonzero flag exact.

In particular \(H_B\) injects into either child group: if one component is a
child shortening, subtract it and the other component is also a shortening.
Hence, for \(M=\max_B|G_B|\),
\[
 |K_B|=|G_B||H_B|\le M^2.
\]
Precomputing whole tables therefore costs \(\operatorname{poly}(S,n)M^2\),
not \(M^{\log n}\). At the root, \(P_B=C_B=\Lambda\); its zero-state
entry \(e_B^+\) is the exact nonzero shortest-vector energy.

## Enumerating only states below a threshold

For an integer threshold \(u\ge0\), let
\[
 A_B(u)=\{s\in G_B:e_B(s)\le u\},\qquad
 W(u)=\max_B|A_B(u)|.
\]
Keep only these states and nonzero entries of energy at most \(u\). A point
of energy at most \(u\) has both child energies at most \(u\), so this pruning
loses no feasible parent optimum. Pairing surviving states and applying (1)
costs at most \(W(u)^2\) per internal table. Distinct compatible pairs may
share a parent label; a dictionary stores only its least value.

Leaves admit output-sensitive enumeration without listing short projected
vectors repeatedly. In fixed dimension \(r\), use SNF to write
\[
 P=\mathcal B\mathbb Z^r,
 \quad C=\mathcal B\operatorname{diag}(s_1,\ldots,s_r)\mathbb Z^r.
\]
A label \(\gamma\), with \(0\le\gamma_i<s_i\), is active exactly when
\[
 \exists m\in\mathbb Z^r:\quad
 \|\mathcal B(\gamma+\operatorname{diag}(s_i)m)\|^2\le u.       \tag{2}
\]
For any integer box of possible labels, (2) is convex quadratic integer
feasibility in \(2r\) variables, with linear box constraints. The witness
variables can also be bounded with polynomially many bits using
\(\mathcal B^{-1}\) and \(u\). Apply bounded quasiconvex integer
feasibility in dimension \(2r\). For integral variables a constraint
\(p\le u\) here has the strict form \(p-u-1<0\), and similarly for the
linear box bounds. The parser receives degree at most two and a radius
bound of polynomial bit length. This costs \(2^{O(r\log(2+r))}\) times
a polynomial in the bit length. Coordinate bisection in a feasible box
recovers a witness with the same polynomial overhead.
[Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/abs/1006.4661)

Recursively bisect label boxes, pruning infeasible boxes by (2). With \(K\)
active labels, at most \(O((K+1)(1+\sum_i\log s_i))\) feasibility calls are
needed. For each singleton label, binary search its integer minimum between
zero and \(u\), using (2) with the label fixed; this is exact fixed-rank CVP.
For the zero label's nonzero entry, use the union of the \(2r\) linear cases
\(m_i\ge1\) or \(m_i\le-1\). This also gives exact fixed-rank SVP without
enumerating duplicate vectors in a coset.

Consequently a complete threshold computation costs
\[
 f(r)\operatorname{poly}(S,n,\log(1+u))(1+W(u))^2,             \tag{3}
\]
for a fixed-dimensional integer-programming factor \(f(r)\). Witness
coordinates are bounded by \(\sqrt u\), and all quotient arithmetic has
polynomial bit length.

## Unknown minimum: avoid paying for the width at twice the answer

Let \(\mu=\lambda_1(\Lambda)^2\), and let \(U\ge\mu\) be the squared norm
of a known basis vector. Use budgets \(T=1,2,4,\ldots\). A capped threshold
computation stops with **CAP** only after discovering \(T+1\) distinct active
states in one table. Leaf box search also stops at that count. Candidate
pairs, repeated labels and duplicate vectors are not state-count caps.

Each call then costs \(f(r)\operatorname{poly}(S,n)(T+1)^2\) and has exactly
three possible outcomes:

* **Complete NO:** \(u<\mu\) and \(W(u)\le T\).
* **Complete YES:** it returns an actual globally least nonzero point.
* **CAP:** \(W(u)>T\), with no conclusion about feasibility at the root.

For fixed \(T\), binary search between zero and \(U\), treating complete NO
as the lower side and complete YES or CAP as the upper side. Return immediately
on any complete YES. This is legitimate because the non-NO predicate is
\[
 (u\ge\mu)\ \lor\ (W(u)>T),                                \tag{4}
\]
which is monotone. CAP is not falsely treated as a feasibility certificate.
At the end, query the first non-NO threshold; if it is CAP, double \(T\).

Once \(T\ge W(\mu)\), no threshold at or below \(\mu\) can cap. Therefore
the first non-NO threshold is \(\mu\), and the round succeeds. The final
budget is less than \(2W(\mu)\); summing its geometric predecessors gives
the total bound
\[
 \boxed{f(r)\operatorname{poly}(S,n)(1+W(\mu))^2.}             \tag{5}
\]
The binary-search factor \(\log U\) is absorbed in the polynomial input-bit
cost. There is no width bound at \(2\mu\), and no product of widths across
tree levels. The same argument applies to rational energies after a common
denominator scaling.

## Large state groups can be harmless, but active width can be exponential

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), \(a\ge2\), and
\(\Lambda=(a+\zeta)R\) with its coefficient Euclidean norm. Its minimum is
\[
 \mu=a^2+1.
\]
Indeed, for nonzero integer \(x\), injectivity of \(1\pm J\) gives
\(|\langle x,Jx\rangle|\le\|x\|^2-1\), so
\[
 \|(a+J)x\|^2\ge(a-1)^2\|x\|^2+2a\ge a^2+1,
\]
with equality at coefficient units. At a nonroot block of stride
\(b=2^t\), its dimension is \(m=n/b\), and
\[
 P_B=\mathbb Z^m,\qquad
 C_B=(a^b-\zeta^b)R_{n/b},\qquad |G_B|=a^n+1.                \tag{6}
\]
The shortening formula follows by evaluation \(\zeta\mapsto-a\) modulo
\(a^n+1\); arbitrary block coordinates can be projected using their
predecessor coordinates outside the block.

For \(a=2\), \(\mu=5\), and
\[
 W(5)\le(2n+1)^5,
\]
since an integer vector of squared length at most five is a sum of at most
five signed coefficient units. Thus exponentially large groups
\(2^n+1\) need only polynomially many active states.

Conversely, choose \(a=\max(2,\lceil\sqrt n\rceil)\), so the input
has polynomial bit length in \(n\) and \(a^2+1\ge n/2\). In a parity block of dimension
\(m=n/2\), all \(2^m\) binary vectors have energy at most \(\mu\).
They represent distinct states: a nonzero difference has squared norm at
most \(m\), whereas the shortening in (6) has minimum at least
\(a^4+1>m\).
Hence
\[
 \boxed{W(\mu)\ge2^{n/2}.}                                  \tag{7}
\]
This is already a free rank-one family. It even satisfies the strict
primitive gap, since nonzero \(y\in(1-J)R\) has \(\|y\|^2\ge2\), giving
\(\|(a+J)y\|^2\ge2a^2-2a+2>a^2+1\).
The displayed basis already attains the minimum. The lower bound measures
the states of this table algorithm in the specified coefficient chart.

## Combining the two total bounds

On an input of length \(S_0\), interleave the deterministic table algorithm
with the bounded-error [polarization decoder](POLARIZATION_DECODING.md) and
return the output of the first completed successful computation. Simulation
in alternating logical steps costs at most a constant times the first
completion time in a common classical-control quantum model. A failure
flag from the decoder leaves the table computation active. Equivalently,
use independent decoder restarts on a reported failure. At fixed error
less than \(1/4\), fresh restarts have bounded expected count, and splitting
the error across attempts, for example as \(\delta 2^{-j}\) at attempt
\(j\ge1\), retains error at most \(\delta\). The expected bound, up to a
constant and the polynomial cost of control, is the smaller of

$$ f(r)\operatorname{poly}(S_0)(1+W(\mu))^2,
\qquad \operatorname{QP}(S_0,\log(1/\delta))\exp(O_r(1+h_*)). $$

Here \(W\) and \(\mu\) refer to the chosen coefficient image, while
\(h_*\) refers to the original metric. The two parameters can be large
together even on a native coefficient input. In the preceding family take
\(a=\lceil n^{1/4}\rceil\), so that \(k=a^2=\Theta(\sqrt n)\). The Gram
determinant is \((a^n+1)^2\). Hence the raw intrinsic slack is

$$ n\log_2(1+1/a^2)-2\log_2(1+a^{-n})=\Theta(\sqrt n). $$

For large \(n\), every binary vector of weight \(k\) in the even block
has energy \(k\le\mu\). Distinct such vectors differ by a vector of
squared length at most \(2k<a^4+1\), the minimum of the block shortening.
Thus \(W(\mu)\ge\binom{n/2}{k}=\exp(\Omega(\sqrt n\log n))\) in this
chart. Both estimates apply to the same polynomial-height data. The
[two-residual graph test](CONDUCTOR_GRAPH.md) nevertheless solves this
family in polynomial time. A uniform quasipolynomial proof needs an
effective treatment of the inputs on which that test also fails.

Suffix energy tests can retain the exact additive congruence and enumerate only the surviving labels. Their width has a direct bound for radix inputs. On dense split-prime inputs, every label at the even/odd cut survives low-dimensional projected energy tests. [Filtered search](JOINT_SYNDROME_SEARCH.md) · [Dimension bound](JOINT_PROJECTION_BOUND.md)
