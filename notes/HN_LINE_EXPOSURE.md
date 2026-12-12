The Euclidean canonical filtration does not itself supply a lower-field
line containing a shortest vector. This obstruction holds for every
original rank-one cyclotomic module. The explicit family below also
shows that elementary modifications of polynomial index need not expose
such a line. These are boundaries of particular constructors, not a
refutation of a quasipolynomial exact-SVP algorithm or of a different
lower-field cover.

The released [canonical-filtration theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L635)
makes each term invariant under all lattice isometries. Let
\(L\) have rank one over \(R_n=\mathbb Z[\zeta_{2n}]\), with
\(n\) a power of two. Multiplication by \(\zeta_{2n}\) has
irreducible characteristic polynomial \(X^n+1\) over \(\mathbb Q\).
The rational span of any nonzero filtration term is therefore all of
\(L\otimes\mathbb Q\). Since the terms are saturated, that term is
\(L\) itself. Thus the Euclidean filtration is exactly \([0,L]\).
The released source also states this rank-one semistability explicitly
in [PartFour.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDetails/P01/PartFour.lean#L115).

Restriction to the lower cyclotomic field preserves the Euclidean
point set and inner product. Merely regarding \(L\) as rank two over
\(R_{n/2}\) consequently leaves this filtration unchanged. This is
about the Euclidean filtration; it does not exclude other auxiliary
Hermitian constructions or changes of metric with separately proved
exact guarantees. The released rank-two theorem returns a proper line
only when its normalized determinant is strictly smaller than that of
the ambient lattice; see
[MeetsTheoremDb](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L538).

For a quantitative obstruction to small-index modifications, take
\(n\ge4\), let \(J\) be the coefficient negacyclic shift on
\(L=R_n=\mathbb Z^n\), and define

\[
G=3I+J+J^{\mathsf T}
 =I+(I+J)^{\mathsf T}(I+J),\qquad
q(x)=\|x\|_2^2+\|(I+J)x\|_2^2.
\tag{1}
\]

This is a positive integral invariant metric. The coefficient sum of
\((I+J)x\) is even, and \(I+J\) is injective. Thus every nonzero
integer \(x\) has \(\|(I+J)x\|_2^2\ge2\). If
\(\|x\|_2^2=1\), then \(x=\pm e_i\) and \(q(x)=3\).
Otherwise \(q(x)\ge4\). Hence the minimum is three, attained exactly
by the \(2n\) signed coefficient units.

The kernel \(K=(I-J)L\) is the even-coefficient-sum sublattice.
For \(0\ne x\in K\), both summands of (1) are at least two.
Equality is attained by
\(x=(I-J)e_0=e_0-e_1\), since
\((I+J)x=e_0-e_2\). Therefore

\[
\lambda_1(L)^2=3,
\qquad \lambda_1(K)^2=4,
\qquad \min_{x\in e_0+K}q(x)=3.
\tag{2}
\]

This is a promised primitive instance with \(B=3\). It is also
indecomposable as an ordinary integral lattice. In any orthogonal
decomposition a vector of energy three belongs to one component:
two nonzero components would contribute at least six. The minimum
vectors \(e_i\) span the space, and their graph of nonzero pairings
is the connected coefficient cycle. They all belong to the same
component, leaving no other component.

Put \(K'=\mathbb Q(\zeta_{2n}^2)\) and
\(R'=\mathbb Z[\zeta_{2n}^2]\). Every saturated rank-one
\(R'\)-submodule containing a minimum vector is exactly one of

\[
M_0=L\cap K'=R',\qquad
M_1=L\cap\zeta_{2n}K'=\zeta_{2n}R'.
\tag{3}
\]

Indeed every minimum is a signed power of \(\zeta_{2n}\), and its
\(K'\)-span is the even or odd coefficient subspace. Saturation
identifies the submodule with the intersection in (3). These are the
only minimum-containing lower-field lines, not all lower-field lines
in \(L\).

The restriction of \(G\) to either coefficient parity subspace is
\(3I_{n/2}\). Writing \(\Delta\) for Gram determinant gives

\[
\Delta(M_i)=3^{n/2}.
\tag{4}
\]

Let \(a=(3+\sqrt5)/2\), so \(a+a^{-1}=3\). Multiplying the
eigenvalues over the roots \(z^n=-1\), using
\(3+z+z^{-1}=(a+z)(a+z^{-1})/a\), yields

\[
\Delta(L)=a^{-n}(a^n+1)^2=a^n+2+a^{-n}.
\tag{5}
\]

Consequently

\[
\Gamma_n:=\frac{\Delta(M_i)^2}{\Delta(L)}
 =\frac{3^n}{a^n+2+a^{-n}},\qquad
\frac14(3/a)^n\le\Gamma_n\le(3/a)^n.
\tag{6}
\]

Since \(3/a>1\), this gap grows exponentially in the field degree.

Now let \(\mathfrak p\subset R'\) have residue size \(Q\), and
let \(U_S\subseteq L\) be the preimage of a one-dimensional
subspace \(S\subset L/\mathfrak pL\). This is exactly the
[elementary modification](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDetails/P01/Modifications.lean#L23)
of a rank-two lower-field lattice. It has integer index \(Q\),
so \(\Delta(U_S)=Q^2\Delta(L)\).
If \(M_i\subseteq U_S\), its strict destabilization condition is

\[
\operatorname{nd}(M_i)<\operatorname{nd}(U_S)
\quad\Longleftrightarrow\quad
Q^2>\frac{\Delta(M_i)^2}{\Delta(L)}=\Gamma_n.
\tag{7}
\]

Here the integer ranks are \(n/2\) and \(n\), respectively.
Thus this way of exposing a minimum-containing line requires
\(Q>\sqrt{\Gamma_n}\ge\tfrac12(3/a)^{n/2}\), an exponential
residue size. Polynomial-size residue modifications cannot provide
that strict line on this family. A sequence of modifications, another
metric, or another exact operation needs its own construction and cost
proof; (7) does not rule those out.

No Lean proof or new formal-audit claim is made in this note. The
identities and bounds above are mathematical arguments; the released
definitions determine precisely which filtration constructor they
exclude.
