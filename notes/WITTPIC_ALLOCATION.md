This continues the [correlation reconstruction](CORRELATION_ROUTE.md) for
the full exact-SVP objective. It replaces a proposed unbounded group solve
by an exact bounded-product algorithm, and identifies which scalar
normalizations preserve nonfree inputs. It does not establish the required
uniform quasipolynomial bound.

**The exact allocation equation.** Use the notation of the correlation
route. For a candidate \(\sigma\), choose the allocation
\(\mathfrak a_0\) which assigns exponent zero to \(\mathfrak q_i\) and
exponent \(e_i\) to \(\bar{\mathfrak q}_i\), with the forced half-exponents
at self-conjugate primes. Put

\[
w=\sigma/\alpha,\qquad
\mathfrak j_0=\mathfrak a_0 I,\qquad
\mathfrak c_i=\mathfrak q_i/\bar{\mathfrak q}_i.
\]

Then \(\mathfrak j_0\bar{\mathfrak j}_0=wR\) and
\(\mathfrak c_i\bar{\mathfrak c}_i=R\).
Write \(W(R)\) for the group of polarized ideal classes: its objects are
pairs \((A,u)\), where \(A\bar A=uR\) and \(u\) is totally positive;
\((A,u)\) is trivial exactly when \(A=vR\) and \(v\bar v=u\).
Products are componentwise, and we quotient by the subgroup of pairs
\((vR,v\bar v)\). Define

\[
T=[(\mathfrak j_0,w)],\qquad C_i=[(\mathfrak c_i,1)].
\]

Reconstruction is exactly

\[
T\prod_{i=1}^t C_i^{a_i}=1,\qquad 0\le a_i\le e_i.
\tag{1}
\]

For a solution, apply the norm-prescribed generator algorithm to
\(\mathfrak j_0\prod_i\mathfrak c_i^{a_i}\) and \(w\).
It supplies the required vector, with the exact norm and ideal membership.
Thus (1) retains the original integral constraints.

**A bounded-product algorithm using only equality tests.** We do not need
an assumed canonical encoding of \(W(R)\). Maintain a list \(S_i\) of the
distinct classes reached after the first \(i\) factors, represented by
actual fractional ideals of relative norm one. Start with \(S_0=\{R\}\).
For every representative \(A\in S_{i-1}\), form
\(A\mathfrak c_i^a\) for \(0\le a\le e_i\), and merge equal classes.
The equality test for representatives \(A,B\) is the norm-prescribed
generator test on \((AB^{-1},1)\), whose norm-ideal hypothesis holds.
Keep one allocation witness for each retained class.

At the final stage, test
\((\mathfrak j_0 A,w)\) for each representative \(A\in S_t\), and return
the generator when this test succeeds. Induction on \(i\) proves that
\(S_i\) contains exactly the reachable prefix classes, so no solution to
(1) is lost. Equality and generator construction are supplied by
[Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373).

If \(M=|\langle C_1,\ldots,C_t\rangle|\), the list has at most \(M\)
entries. Pairwise merging gives

\[
O\!\left(M^2\sum_i(e_i+1)\right)
\]

polynomial-time ideal and norm-prescribed-generator operations.
The actual representatives have polynomial bit size: every stored one is
a bounded prefix product, and
\(\sum_i e_i\log N(\mathfrak q_i)\le\frac12\log N(\mathfrak d_\sigma)\).
One may therefore choose between this class-merging algorithm and direct
allocation enumeration. No quasipolynomial upper bound for \(M\), or for
the alternative enumeration, has been proved in the target class.

The interval restriction in (1) cannot be omitted. A map from binary
allocations to \(\prod_i C_i^{a_i}\) is a homomorphism from
\(\mathbb F_2^t\) only if every \(C_i^2=1\).
An unbounded solution in \(\mathbb Z^t\) need not lie in the required box.
Quantum algorithms for group order and discrete logarithms do not by
themselves enforce that box.

**An unconditional order-17 example.** Let

\[
R=\mathbb Z[\zeta_{64}],\qquad
\mathfrak p=(193,\zeta_{64}-94),\qquad
\bar{\mathfrak p}=(193,\zeta_{64}-154),\qquad
I=\mathfrak p/\bar{\mathfrak p}.
\tag{2}
\]

Here \(94\cdot154\equiv1\pmod{193}\).
The lattice is \(I\), with coefficient metric
\(q_0(x)=\operatorname{Tr}(x\bar x)/32\).
It is integral and unimodular because \(I\bar I=R\).
The checked data gives a rational coefficient basis \(B\), integral
matrices

\[
G=B^{\mathsf T}B,\qquad J=B^{-1}J_{\mathrm{coeff}}B,
\qquad \det G=1,\quad J^{32}=-I,\quad J^{\mathsf T}GJ=G.
\tag{3}
\]

An exact rational-LDL search through energy two contains only zero, and an
explicit point has energy three. Hence this input has minimum three.
All norm-three vectors are primitive, since every vector in \((1-J)I\)
has even energy. An explicitly checked vector \(v\pm J^av\) has energy
four in that kernel. Thus the kernel minimum is exactly four, and this is
a promised primitive-decoder positive instance at \(B=3\).

Here is a certificate for the group order that does not assume a computed
class group is complete. Let \(\beta\in R\) have coefficient vector

\[
\begin{split}
(&4,-3,4,11,-6,-7,0,4,\ 4,-3,2,-9,3,11,2,3,\\
 &-7,2,-1,-9,7,-3,-12,5,\ -11,1,10,-2,3,-7,-7,10).
\end{split}
\tag{4}
\]

The exact multiplication determinant is \(193^{17}\).
Lift the root \(94\) of \(X^{32}+1\) from modulus \(193\) to modulus
\(193^{17}\) by Hensel's rule. The certificate verifies that \(\beta\)
vanishes at this lifted root. Thus
\(\beta R\subseteq\mathfrak p^{17}\), and equality follows from their
equal index \(193^{17}\). Consequently

\[
I^{17}=(\beta/\bar\beta)R,\qquad
(\beta/\bar\beta)\overline{(\beta/\bar\beta)}=1.
\tag{5}
\]

The polarized class \(C=[(I,1)]\) therefore has order dividing seventeen.
It is nontrivial, because a norm-one generator would give a norm-one
vector of the lattice, which the exact search excludes. Thus \(C\) has
order exactly seventeen.

The underlying ideal \(I\) is also nonprincipal. If \(I=\gamma R\), then
\(\gamma\bar\gamma\in R^\times\), and

\[
I^2=(\gamma/\bar\gamma)R
\]

has a norm-one generator. Combining this with (5), using
\(17-8\cdot2=1\), would give a norm-one generator of \(I\), a contradiction.
Thus the ordinary ideal class of \(I\) also has order seventeen.
In particular the allocation map \(b\mapsto C^b\), \(b\in\{0,1\}\), is not
a homomorphism from \(\mathbb F_2\). This is an arithmetic example within
the original input model, not an abstract choice of an unrelated group.

**What a quadratic scalar tower preserves.** Let \(K'/K\) be an extension
of degree \(d=2^a\). For any ideal \(A\) of \(R\),

\[
N_{K'/K}(A\mathcal O_{K'})=A^d.
\tag{6}
\]

If the extended ideal in (6) were principal, \(A^d\) would be principal.
An ideal class of odd order \(h\) with \(\gcd(h,d)=1\) can satisfy this
only when it was already principal: combine \(A^h\) and \(A^d\) using
Bezout. Applying this to (2), \(I\) remains nonprincipal in every
power-of-two cyclotomic scalar-extension tower.

This excludes a proof step which silently makes every rank-one input free
by quadratic scalar extension. The scalar phase lift can still be used
while carrying the module and its ideal class. In the reconstruction
above the class is retained explicitly by (1); the remaining algorithmic
problem is to control its bounded reachable set and the correlation
candidate search, not to discard the class.

[nonfree_class.py](../code/experiments/nonfree_class.py) replays (2)--(5) with
integer and rational arithmetic, including the Hensel certificate.
Its data was proposed with PARI, but no conditional class-number output is
used in the proof. The exact small-energy exclusion supplies the necessary
nontriviality. The retained matrices instantiate a nonfree rank-one input
for future sampler and reconstruction checks.

[ClassTower.lean](../formalization/ClassTower.lean) formalizes the group-theoretic
argument in (6): under the explicit extension--norm identity, a nontrivial
class annihilated by an odd exponent survives every power-of-two degree.
It also proves that a homomorphism cannot map an element of order dividing
two to a nontrivial element annihilated by seventeen.
The number-field norm maps, the data certificate, and the bounded-product
algorithm are mathematical constructions here, not Lean instantiations of
that group lemma. The universal quantum SVP algorithm is not supplied.
