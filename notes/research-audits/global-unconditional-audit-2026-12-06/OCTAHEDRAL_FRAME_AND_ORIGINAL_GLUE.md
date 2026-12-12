# Octahedral frames: exact source restriction and retained gluing

**Review status:** author, root, proof auditor and results auditor
completed full saved final repository-copy reviews through (5), all PASS,
including the quantum maximal-order acquisition refinement.
No mathematical program, experiment, verifier or build was run.

The actual canonical source restricts its integral symmetries to the
axis-fixing group. A complete octahedral field frame is nevertheless
acquired in quantum polynomial time, together with its maximal order
and retained original-module gluing. The proved numerical index bound
is exponential in n; it supplies neither a quasipolynomial selector nor
an original short-word optimizer.

## 1. The original integral automorphism group cannot permute the axes

Retain the actual FREE integral selfdual binary Hermitian R-module L,
K=Q(zeta_(2n)), n>=4 dyadic, and canonical rank-four quartic source
C=A F. The fixed U-real generator has I(F)>0, J(F)!=0 and Delta(F)>0.
Use the unitary determinant orientation. Its sextic
T=Jac(F,Hess(F))/36 has the projective octahedral six-point shape.

If g is a K-linear unitary automorphism preserving L, its action on
Gamma_R^4 L preserves the unique first canonical piece and therefore
the dual line C_K. At each complex embedding, normalize g to determinant
one by a scalar square root of det(g). This is an embeddingwise proof;
it does not assume that square root is in K. The normalized action sends
F to lambda F. Invariance of I and J gives lambda^2=lambda^3=1,
so lambda=1. In the real spectral model, the resulting SO(3) rotation
centralizes the simple-spectrum trace-zero selfadjoint operator.
Its centralizer consists exactly of the determinant-one diagonal sign
matrices in an eigenbasis: the Klein four group.

Consequently every original integral unitary automorphism fixes each
geometric spectral axis and normalizes each corresponding quadratic
pair algebra. The full octahedral permutation action cannot preserve
the ORIGINAL L. This is an actual canonical-source statement, not an
arbitrary-ideal example. It does not restrict bounded-denominator maps,
mixed tensor corrections or symmetries after an unproved change of
source. In particular it is not silently applied to a scalar extension's
possibly different canonical filtration.

## 2. A finite-degree unitary frame is acquired, but its lattice images differ

There is no need to treat the archimedean diagonalization as an unpriced
oracle. A frame can be materialized over a bounded-degree CM extension
E/K, with all field and output bits charged. One explicit construction is:

* In the acquired rational determinant-one binary chart, apply the
  two-dimensional Hermitian Cholesky formula. Its first diagonal entry
  is totally positive; adjoining its positive square root gives an
  orthonormal determinant-one chart over a totally real extension of
  degree at most two.
* Split the real spectral cubic, degree at most six over that real
  field. Its three roots stay real at every embedding. Solve for three
  eigenvectors, and adjoin the square roots of their totally positive
  squared lengths, total relative degree at most eight.
* Orient the resulting orthogonal eigenbasis. Its SO(3) matrix lifts
  to SU(2) after one further totally positive square root. If
  1+trace(R) is nonzero use the usual scalar quaternion coordinate
  sqrt(1+trace(R))/2; if it is zero, R is a half-turn and a normalized
  rational kernel vector of R-I supplies its axis.

All radicands used are totally positive when nonzero, so the real
extension remains totally real and its compositum with K is CM. A safe
bound is [E:K]<=2*6*8*2=192. Nonzero algebraic pivot choices remain
nonzero under every embedding. The relative degrees and number of
field operations are absolute constants, and their heights are
polynomial in the written acquired source. This only acquires a field
frame, not an integral frame of L.

The maximal order is also acquired in the retained QUANTUM model.
Construct an order A_E with polynomial written size, factor its
discriminant by [Shor's algorithm](https://arxiv.org/abs/quant-ph/9508027),
and apply [Buchmann--Lenstra, Theorem1.2 and the proof of Theorem1.3,
pp225,254](https://www.numdam.org/item/JTNB_1994__6_2_221_0.pdf).
Their polynomial-time construction obtains O_E from A_E and the radical
of its discriminant. Since [E:Q]<=192n and every written height here is
polynomially bounded, this is quantum polynomial time in the actual
source bits. Amplification and all field/order output bits are charged.
This removes the supplied-order qualifier; it supplies no optimizer.

The standard binary octahedral matrices have entries in Q(zeta_8),
already contained in K. Conjugate them by the acquired unitary frame.
They give determinant-one unitary lifts in E, with 24 projective
classes and 48 signed matrices. Each sends T to a root-of-unity
multiple (in fact a sign) of T. Opposite lifts have the same lattice
image. Original membership and the original K-rational subspace are
retained; no arbitrary CM ideal optimizer is invoked.

## 3. A local Cartan bound from the primitive sextic discriminant

Let B be a DVR with fraction field k, uniformizer pi and residue size q.
Let f be a coefficient-primitive binary sextic in B[X,Y], with nonzero
ordinary discriminant. Suppose u in SL_2(k) satisfies f composed with u
=epsilon f for a local unit epsilon. Write its Cartan decomposition

    u=k1 diag(pi^m,pi^-m) k2, m>=0, k1,k2 in GL_2(B).

The determinant units in k1,k2 do not change discriminant valuations.
If f1=f composed with k1, integrality of epsilon f composed with k2^-1
forces its coefficients of X^2Y^4,XY^5,Y^6 to have valuations at least
2m,4m,6m respectively. The universal sextic discriminant polynomial
belongs to the ideal generated by these three coefficients: setting
them all zero leaves a factor X^3 and hence zero discriminant.
It follows that

    2m<=v(disc(f)),
    [B^2+u B^2:B^2]=q^m<=q^(v(disc(f))/2).           (1)

This lemma applies to the explicit determinant-one lifts in Section2.
It does not assume that arbitrary projective representatives have
unit determinant or that determinant square roots already lie in K.

## 4. The exact primitive discriminant and global index bound

Put d=(Delta(F))A^6 and c=A^3 coeff_L(T). The saturated coefficient
sextic line is (A^3c^-1)T. In ordinary discriminant conventions,

    disc(T)=-2^18 Delta(F)^5,
    D_T=(2^18)d^5 c^-10 subset R.                    (2)

For normalization, at F=X^4+Y^4 one has Delta(F)=256 and
T=32XY(X^4-Y^4). The ordinary discriminant of XY(X^4-Y^4) is -256,
so the ratio in (2) is -2^18. The general identity also follows by
converting Duke's classical discriminant identity: his sextic is
-T/32 and his quartic discriminant is Delta(F)/256. See
[Duke, Section5, Lemma2](https://www.math.ucla.edu/~wdduke/preprints/elliptic.pdf).
The ordinary degree-ten discriminant of a primitive local sextic
proves integrality of the ideal D_T, including when A is nonprincipal.

Let Lambda=O_E tensor_R L, with its extended Hermitian form, and form
by exact module arithmetic using the acquired O_E

    M=sum_(24 projective classes g) g Lambda.

All local primitive sextic discriminant ideals are D_T O_E: extension
is flat and preserves the actual coefficient ideals. The sum quotient
M/Lambda is a quotient of the sum of gLambda/(gLambda intersect Lambda).
Apply (1) and multiply over the at most24 images to obtain

    [M:Lambda]<=Norm_E(D_T O_E)^12.                  (3)

This is an ordinary finite abelian-group index, acquired by exact
module sums. If e=[E:K], the canonical bound
Norm_K(d)^(1/n)<=D0=32*96^(-3/5), together with c integral, gives

    Norm_K(D_T)^(1/n)<=2^18 D0^5,
    [M:Lambda]<=(2^18 D0^5)^(12 e n)=exp(O(n)).      (4)

The constant e is bounded as in Section2. This removes uncontrolled
original coefficient height from the numerical index bound, but (4)
does not give a quasipolynomial bound.

## 5. Selfduality identifies the exact glue, not a sparse selector

Use the Hermitian O_E-dual, not a silently normalized absolute trace
dual. Original selfduality and unitarity of all g give

    M^#=intersection_g gLambda subset Lambda subset M,
    [M:Lambda]=[Lambda:M^#],
    [M:M^#]=[M:Lambda]^2.                            (5)

Thus Lambda is retained as an explicit intermediate Hermitian-integral module
in a group-stable finite gluing problem. The original R-module L is
also retained: Lambda intersect K L=L, since O_E intersect K=R.
Consequently (M intersect K L)/L injects into M/Lambda; no new extension
word is accepted as original without this exact check.
This Hermitian integrality does not assert an integral ordinary Gram
for the normalized absolute trace metric on O_E; such a normalization
must be priced separately before invoking an ordinary integral solver.

Quantum-polynomially acquiring M, M^# and the finite module does not
list its potentially exponential number of classes, or solve a shortest-word
problem on M. The existing finite-index/metric-normalization and
projected-fibre priors charge these numerical glue and optimization
costs. A sparse or mixed tensor method may avoid enumerating them,
but no such method follows from the finite group or (3) alone.

The new concrete consequences here are the original-source Klein-four
restriction, an explicitly acquired finite-degree frame, and the
primitive-discriminant bound for its retained gluing. No hardness result
or obstruction to all sparse corrections is asserted. The remaining
task is an input-derived selector that exploits this original glue or
produces a useful low-energy anchor while charging every failed branch.

The spectral frame and three-pair interpretation use the already
published [quartic spectral bank](QUARTIC_SPECTRAL_PAIR_BANK.md).
The numerical-index versus algorithm distinction retains
[metric normalization scope](ALL_METRIC_NORMALIZATION_SCOPE.md)
and [projected-fibre costs](PROJECTED_FIBER_COST_AND_CONDITIONING.md).
The full finite group and classical discriminant identity are not new
covariant constructions. The calculation here bounds the exact actual
lattice gluing retained when that group is used.

Final repository copy through (5): all four full saved reviews PASS,
including the quantum-order acquisition refinement and direct primary-source
verification. Previously frozen mathematical bodies are unchanged.
