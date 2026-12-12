The full quasipolynomial quantum exact-SVP target remains open in this workspace.
The restriction of exact SVP to dyadic units is false, even for a free rank-one
module. The counterexample below rules out that proposed simplification of the
scalar-tower route.

Let

\[
R=\mathbb Z[X]/(X^{16}+1),\qquad T(x_0,\ldots,x_{15})=(-x_{15},x_0,\ldots,x_{14}),
\]

\[
G=12I+\sum_{h=1}^7a_h(T^h+(T^h)^{\mathsf T}),\qquad
(a_1,\ldots,a_7)=(6,3,-4,-5,-6,-3,-2),\quad q(x)=x^{\mathsf T}Gx.
\tag{1}
\]

Then

\[
G=G^{\mathsf T}>0,\qquad T^{16}=-I,\qquad T^{\mathsf T}GT=G,
\]

\[
\boxed{\quad\min_{0\ne x\in R}q(x)=10,\qquad
\min_{j\ge0,\,u\in R^\times}q((1+X)^ju)=12.\quad}
\tag{2}
\]

Thus even an exact optimizer over the entire infinite family of dyadic units
would return the wrong answer for this input. Quantum acceleration of that
restricted optimization cannot restore exactness.

An explicit shortest vector is

\[
\alpha=1-X+X^3,\qquad q(\alpha)=10,\qquad
N_{\mathbb Q(\zeta_{32})/\mathbb Q}(\alpha)=97.
\tag{3}
\]

The independent exact replay finds 64 shortest vectors: the two scalar orbits
of \(1-X+X^3\) and \(1-X^2+X^3\). Both orbit representatives have algebraic norm
97. The orbit count and these determinant norms are checked by the replay;
the Lean argument below proves the minimum and exclusion of every dyadic unit
without relying on a formal field-norm computation or the orbit count.

The two modular characters are

\[
\chi_a(x)=\sum_{i=0}^{15}x_i a^i\pmod {97},\qquad a\in\{19,46\}.
\tag{4}
\]

Both satisfy \(a^{16}=-1\pmod {97}\). Therefore

\[
\chi_a(Tx)=a\chi_a(x),\qquad \chi_a(xy)=\chi_a(x)\chi_a(y).
\]

An exact enumeration certificate proves

\[
q(x)\le10\Longrightarrow
x=0\ \lor\ \bigl(q(x)=10\ \land\
(\chi_{19}(x)=0\ \lor\ \chi_{46}(x)=0)\bigr).
\tag{5}
\]

If \(u\) is a unit, \(\chi_a(u)\ne0\), since its inverse maps to an inverse.
Also \(1+19=20\) and \(1+46=47\) are invertible modulo 97, with explicit inverses
34 and 64. Every \((1+X)^ju\) consequently has both characters nonzero, so (5)
excludes it from energy at most ten. All energies in (1) are even. This gives
the lower bound twelve in (2), attained by the unit \(1\).

The finite coverage proof uses an exact integer sum of squares obtained by
clearing denominators in an LDL factorization:

\[
Cq(x)=\sum_{i=0}^{15}w_i\left(p_ix_i+\sum_{j>i}b_{ij}x_j\right)^2,
\qquad C,w_i,p_i\in\mathbb Z_{>0}.
\tag{6}
\]

The certificate has 1,975 nodes. At each node it records an integer interval
for the next coordinate. The checker verifies both omitted endpoint energies
exceed the remaining bound and that the quadratic term is monotone beyond
those endpoints. Induction then proves that every feasible integer vector
reaches a checked leaf. No floating-point pruning or unimplemented SVP oracle
is used by the checker or replay. This enumeration is a finite research proof,
with no quasipolynomial complexity claim.

The checked components are:

- [ExactEnumeration.lean](../formalization/ExactEnumeration.lean): a generic soundness
  theorem for the integer enumeration certificate.
- [DyadicCounterexampleData.lean](../formalization/DyadicCounterexampleData.lean): the full
  Gram matrix, positive square weights, certificate, and kernel computation.
- [DyadicCounterexample.lean](../formalization/DyadicCounterexample.lean): identity (6),
  statement (5), minimum ten, scalar isometry, and an actual inhabitant of the
  original `IntegralCyclotomicLattice 4 1` input type.
- [DyadicUnits.lean](../formalization/DyadicUnits.lean): negacyclic multiplication, units
  through their actual integer inverses, all nonnegative ramified powers,
  modular-character transport, and the dyadic minimum in (2).

[dyadic_counterexample.py](../code/experiments/dyadic_counterexample.py) reproduces
the certificate and [exact data](../code/experiments/dyadic_counterexample.json)
without PARI, linear programming, or floating-point arithmetic. The initial
discovery used an [adversarial metric search](../code/experiments/adversarial_sunit_probe.py):
linear programs proposed forms and complete rational enumeration supplied new
dyadic comparison vectors. After three candidate targets, the third produced
the norm-97 obstruction. Rounding to the small coefficients (1) was followed
by the independent exact replay.

The [larger random probe](../code/experiments/large_sunit_probe.json) had not found this
obstruction: 45 completed degree-16/32 instances had a dyadic minimizer and
three degree-32 instances exceeded the enumeration budget. Those bounded
observations give no coverage theorem. Likewise, the earlier degree-eight
searches do not extend to degree sixteen.

For the existence direction, the ramified reduction must therefore retain
primitive vectors with odd algebraic norm. Its affine-coset formulation does
retain them. A primitive vector in the local ring at two need not be a global
unit. This distinction leaves the full tower and quantum optimization problem
intact while eliminating the unsound global-unit restriction.
