# Restoring the canonical primitive coset in the conditioned code

The conditioned odd-code problem is exactly a canonical primitive-coset
problem on a saturated module. The scalar is \(\pi/2\), and its
inverse on the field is the integral operator \(2/\pi\). This
restores the canonical ramified kernel without losing the polynomial
numerical radius. It does not supply the missing low-energy optimizer.

Use the data and certificates of
[CONDITIONED_ODD_CODE.md](CONDITIONED_ODD_CODE.md). Write
\(b=m+p\), \(R=\mathbb Z[\zeta_{2n}]\),
\(F=\mathbb Q(\zeta_{2n})\), \(\pi=1-\zeta_{2n}\),
and \(W_F\subseteq F^b\) for the field-rank-\(r\) rational code
subspace. Its real scalar extension is the code space \(W\).
Identify each orbit block with \(R\) so its signed permutation
\(\mathcal S\) is multiplication by \(\zeta_{2n}\); a signed
reordering of the coefficient basis has no effect on coordinatewise
oddness. Define

\[
I=W_F\cap R^b,\qquad d=\frac2\pi=\sum_{j=0}^{n-1}\zeta_{2n}^j\in R.
\]

The module \(I\) is saturated in \(R^b\), torsion-free of rank
\(r\), and hence projective. Integer kernel/HNF arithmetic computes
its integral basis. No freeness or principal-ideal assumption is used.

## Exact scalar identities

In a coefficient block, all entries are odd exactly when its polynomial
is congruent to \(d\) modulo \(2R\). Therefore

\[
(2\mathbb Z+1)^{bn}=d\mathbf1+2R^b
                 =d(\mathbf1+\pi R^b).
\tag{1}
\]

This statement also holds in the inverse-power orbit basis: its basis
vectors are a signed permutation of the usual power basis, and the
all-odd residue class modulo two is unchanged.

Saturation gives

\[
I\cap\pi R^b=\pi I.
\tag{2}
\]

Indeed, if \(x=\pi z\in I\) with \(z\in R^b\), then
\(z=\pi^{-1}x\in W_F\), hence \(z\in I\). The reverse
inclusion is immediate.

The original known coset representative supplies an odd code point
\(y_0=A\delta\). Put \(u_0=(\pi/2)y_0\). Equations (1)--(2)
imply \(u_0\in I\), \(u_0\equiv\mathbf1\pmod{\pi R^b}\),
and

\[
\boxed{
W\cap(2\mathbb Z+1)^{bn}
\ \xleftrightarrow[\ y=du\ ]{\ u=(\pi/2)y\ }\quad
 u_0+\pi I.}
\tag{3}
\]

All quantities in (3) are rational coefficient vectors. The left side
is integral by definition; the right side is an ordinary integral
module coset. A real point satisfying the left-side conditions lies
in the rational subspace automatically, since it is an integer point
of a rational subspace.

For the even code, the same scalar gives

\[
W\cap(2\mathbb Z)^{bn}=2I
\ \xleftrightarrow[\ y=du\ ]{\ u=(\pi/2)y\ }\quad
\pi I.
\tag{4}
\]

Thus the inherited even-kernel promise becomes precisely the canonical
\(\pi I\) promise after this scalar change. This avoids identifying
the canonical kernel of \(W\cap\mathbb Z^{bn}\) with the even
subcode before changing scalars.

## The restored module is an embedded copy of the original input

The earlier exact code theorem states

\[
I=W\cap\mathbb Z^{bn}=\tfrac12 A(K),\qquad K=\pi L.
\]

Equivariance of \(A\) therefore yields

\[
\boxed{I=\frac\pi2 A(L),\quad
       \pi I=\frac\pi2 A(K),\quad
       u_0+\pi I=\frac\pi2 A(C).}
\tag{5}
\]

Consequently \(A'=(\pi/2)A:L\longrightarrow I\) is an exact
\(R\)-module isomorphism. Its inverse on \(I\) is
\(u\mapsto F_Adu\), where
\(F_A=(A^{\mathsf T}A)^{-1}A^{\mathsf T}\).
The displayed matrices and their inverses have polynomial coefficient
bit length in the original input and the sampling certificates.

Moreover reduction of the saturated embedding induces an injection

\[
I/\pi I\hookrightarrow R^b/\pi R^b\cong\mathbb F_2^b.
\]

Its image has dimension \(r\) and contains \(\mathbf1\), which
selects the primitive coset in (3). There are exactly \(2^r\)
residue classes, as for the original input. The extra ambient channels
do not increase the module rank of \(I\).

## Metric, radius and promise

Let \(Q\) be the rational ambient metric from the conditioned-code
form, with \(I_{bn}/101\preceq Q\preceq I_{bn}\), and threshold
\(H=\gamma B\). Let \(D_d\) be the integral coefficient matrix
of multiplication by \(d\) on every block, and put

\[
Q'=D_d^{\mathsf T}QD_d.
\tag{6}
\]

At an embedding \(\zeta\mapsto\zeta^a\), with odd \(a\),

\[
1\le|d(\zeta^a)|=\frac2{|1-\zeta^a|}
\le\frac1{\sin(\pi/(2n))}\le n.
\]

The last bound follows from \(\sin t\ge2t/\pi\) for
\(0\le t\le\pi/2\). Negacyclic Fourier diagonalization hence gives

\[
\boxed{\frac1{101}I_{bn}\preceq Q'\preceq n^2I_{bn},
       \qquad\kappa(Q')\le101n^2.}
\tag{7}
\]

Both \(Q'\) and the submodule \(I\) retain the scalar symmetry.
For \(u\in I\), define \(q'(u)=u^{\mathsf T}Q'u\). The exact
primitive decision problem is

\[
\boxed{\exists u\in u_0+\pi I:\ q'(u)\le H,
\qquad\forall 0\ne v\in\pi I:\ q'(v)>H.}
\tag{8}
\]

For \(u=A'x\), equations (5)--(6) give

\[
q'(u)=\gamma q(x).
\tag{9}
\]

In particular \(\|u\|^2\le101H\) on the feasible set, so the
polynomial numerical radius is unchanged up to the same absolute
factor. At fixed ring rank, \(H\) is bounded by a fixed polynomial
in \(D\) times \(\log(S+2)\), where \(S\) is full input length.
The ambient metric has polynomially bounded condition number even
though no well-conditioned integral basis of \(I\) has been supplied.

Equation (9) also shows that \(\gamma^{-1}q'\), restricted to
\(I\), has integral Gram entries in the transported input basis.
Dividing by \(\gamma\) restores the original numerical threshold
\(B\). One cannot assert simultaneously an integral metric, the
small numerical threshold \(H\), and a lower energy spacing bounded
just in dimension. The distinction matters for any quantum filtering
or spectral argument.

The theorem restores a canonical interface for future structural and
quantum algorithms. It is the original problem in a quantitatively
controlled saturated presentation. Efficient Fourier charts, scalar
multiplication and HNF do not yet minimize (8).

## Focused Lean formalization

[CanonicalCode.lean](../formalization/CanonicalCode.lean) formalizes the actual
geometric endomorphism \(S_J=\sum_{j<n}J^j\), both
\((1-J)S_J=S_J(1-J)=2\) identities, its exact scalar coset image,
coefficientwise oddness, the inverse characterization
\((1-J)y=2x\), bounded decision transport, and strict kernel-gap
transport. The [focused replay](../formalization/check_canonical_code.py) checks
all 16 named statements with warnings treated as errors; the
[axiom report](../formalization/canonical_code_audit.json) lists only the standard
\(\texttt{propext}\), \(\texttt{Classical.choice}\), and
\(\texttt{Quot.sound}\) dependencies.

The Lean interface explicitly assumes a twice-saturated, J-stable
additive subgroup and an anchor with all-odd geometric image. The
instantiation by \(W_F\cap R^b\), the analytic frame, rational
spectral bounds, and quantum optimizer are not claimed formalized.
The original global audit was not changed; this is a separate replay.
