This note investigates the primitive-coset decoder from
[PRIMITIVE_COSET.md](PRIMITIVE_COSET.md) by a quadratic scalar split.
The exact block identities are valid; unpreconditioned greedy Schur descent
is false. A polynomial arithmetic preprocessing step repairs the explicit
counterexample family. This is not yet a proof of the universal
quasipolynomial quantum algorithm. No new Lean formalization is asserted.

**The canonical scalar split.** For this calculation assume a given free
coefficient basis of \(R_n^r\), where
\(R_n=\mathbb Z[X]/(X^n+1)\), \(n=2m\), and \(m\ge2\) is a power of two.
Write \(x=a(X^2)+Xb(X^2)\). Each half has rank \(r\) over \(R_m\).
If \(T\) is its standard scalar action, upper scalar multiplication is

\[
\mathcal J(a,b)=(Tb,a).
\]

An invariant symmetric integral metric consequently has the exact form

\[
G=\begin{pmatrix}A&B\\B^{\mathsf T}&A\end{pmatrix},\qquad
T^{\mathsf T}AT=A,\quad B=B^{\mathsf T}T,\quad BT=TB.
\tag{1}
\]

Since
\((I+T)^{-1}=\frac12\sum_{j=0}^{m-1}(-T)^j\), the matrix
\(H=(I+T)^{-1}B\) is symmetric, commutes with \(T\), and has integral
double. Expansion gives

\[
q(a,b)=q_{A-2H}(a)+q_{A-2H}(b)+q_H(a+b)+q_H(a+Tb).
\tag{2}
\]

The four terms need not be positive quadratic forms. For example,
at degree four \(G=3I+2(\mathcal J+\mathcal J^{\mathsf T})\) is positive
definite but \(A-2H=-I\). Thus (2) is an identity, not four independent
positive recursive subproblems.

Completing the square gives positive lower-field metrics instead:

\[
P=A^{-1}B,\qquad S=A-B^{\mathsf T}A^{-1}B\succ0,
\qquad
q(a,b)=q_A(a+Pb)+q_S(b).
\tag{3}
\]

Both \(A\) and \(S\) are \(T\)-invariant; the rational denominators can be
cleared. The exact value after eliminating \(a\) is

\[
F(b)=q_S(b)+\min_{a\ {\rm admissible}}q_A(a+Pb).
\tag{4}
\]

For the primitive class at ring rank one, \(a,b\) have opposite coefficient-sum
parities. If \(b\) is odd, the minimum in (4) is over even \(a\).
The second summand is therefore an affine integral closest-point value,
and cannot be dropped merely because \(S\) is positive.

For the same reason the exact Gibbs marginal is

\[
\Pr(b)\ \propto\ e^{-\beta q_S(b)}
 \sum_{a\ {\rm admissible}}e^{-\beta q_A(a+Pb)}.
\tag{5}
\]

Preparing normalized conditional states of \(a\) supplies neither the
conditional partition factor in (5) nor a bound on the probability of
obtaining a low-energy integral vector.

Even ring rank one does not bound the ordinary linear interface dimension
at this split. For \(G=3I+\mathcal J+\mathcal J^{\mathsf T}\), (1) has
\(A=3I_m\) and \(B=I_m+T\), whose determinant is two and rational rank is
\(m\). This family is a promised decoder instance: its ambient minimum is
three and its primitive kernel minimum is four, as follows from
\(q(x)=\|x\|^2+\|(I+\mathcal J)x\|^2\).
This rules out a boundary bound based just on ordinary matrix rank.
It is not a quantum runtime lower bound.

**Testing optimum retention.** A potentially useful recursive claim would be:
some shortest primitive vector has its odd coefficient projection shortest
for the lower Schur metric. The following exact promised instance disproves
that claim before preprocessing.

Let \(J\) be the degree-eight negacyclic shift and put

\[
U=\sum_{i=1}^{7}J^i=\frac{I+J}{I-J},\qquad
V=\sum_{i=1}^{7}(-J)^i=U^{-1},\qquad
G=(U^2)^{\mathsf T}U^2.
\tag{6}
\]

These are integral commuting scalar matrices; the displayed fractions denote
identities over \(\mathbb Q\), with the integral sums defining the matrices.
The first row of \(G\) is

\[
(161,148,112,60,0,-60,-112,-148).
\]

Because \(U\) is integral unimodular, \(G\) is isometric to the standard
coefficient lattice. Its shortest vectors are precisely
\(\{\pm J^jv:0\le j<8\}\), where

\[
v=V^2e_0=(-7,6,-4,2,0,-2,4,-6),\qquad q(v)=1.
\tag{7}
\]

The map \(U\) preserves coefficient-sum parity, so the kernel
\((I-J)\mathbb Z^8\) has minimum two. Thus the primitive coset with
bound one satisfies the decoder promise.

Let \(K\) now denote the degree-four negacyclic shift. In the split (1),

\[
A=161I+112(K+K^{\mathsf T}),\quad
B=148I+148K+60K^2-60K^3,\quad
S=\frac{23I-16(K+K^{\mathsf T})}{119}.
\tag{8}
\]

The odd-sum projection of (7) is the even-index coefficient half
\(p=(-7,-4,0,4)\), and

\[
q_S(p)=\frac{71}{119},\qquad
w=(0,-1,-1,-1),\quad q_S(w)=\frac5{119}.
\tag{9}
\]

The latter value is the exact lower primitive minimum, not just an upper
bound obtained by search. Indeed \(D=I+K-K^3\) is an integral unit, with
inverse \(-I+K-K^3\), and

\[
D^{\mathsf T}(119S)D
=5I-2(K+K^{\mathsf T})
=(2I-K)^{\mathsf T}(2I-K).
\tag{10}
\]

For any nonzero integral \(y\),

\[
\|(2I-K)y\|^2=\|y\|^2+2\|(I-K)y\|^2\ge1+2\cdot2=5.
\]

Here \(I-K\) is injective and its squared coefficient norm is positive
and even. The unit \(D\) preserves parity, and \(w\) attains the bound.
Every rotation of (7) swaps or lower-rotates its two halves. Since \(S\)
is lower-scalar invariant, every upper shortest vector has odd-projection
energy \(71/119\). None has a Schur-minimal odd projection.
This disproves the stated greedy rule, not the target algorithm.

**A constructive normalization of this family.** The obstruction in (6)
can be removed without knowing a shortest vector. More generally, for
every power of two \(n\ge4\), use the same sums up to \(n-1\) and consider

\[
G_t=(U^t)^{\mathsf T}U^t,\qquad t\in\mathbb Z.
\tag{11}
\]

Given the matrix \(G_t\), the following algorithm does not need \(t\).
Compare the common diagonal entries of the current \(G\),
\(U^{\mathsf T}GU\), and \(V^{\mathsf T}GV\). Take a strictly smaller
one if present, accumulating the integral unit transport. Otherwise stop.
For the family (11), the stopping matrix is exactly \(I\); its coordinate
unit, transported back, is a shortest vector of the original metric.

To prove this, diagonalize \(J\) over \(\mathbb C\) only for the analysis.
Its eigenvalues are \(\zeta_j=e^{(2j+1)\pi i/n}\), and the squared singular
values of \(U\) are

\[
h_j=\left|\frac{1+\zeta_j}{1-\zeta_j}\right|^2
=\cot^2\frac{(2j+1)\pi}{2n}.
\]

They occur in reciprocal pairs, since \(U(-J)=U(J)^{-1}\).
Consequently the common diagonal
\(c_t=\frac1n\sum_jh_j^t\) is even in \(t\) and strictly increasing
with \(|t|\). Each greedy step changes \(t\) by one toward zero.
If \(h_{\max}=\cot^2(\pi/(2n))>1\), then

\[
n c_t\ge h_{\max}^{|t|},\qquad
|t|\le\frac{\log(nc_t)}{\log h_{\max}}.
\tag{12}
\]

Since \(h_{\max}\ge\cot^2(\pi/8)>1\), there are
\(O(\log n+\operatorname{bits}(c_t))\) steps.
All intermediate metrics have diagonal at most the input \(c_t\); positivity
bounds their other entries by \(c_t\). The accumulated transport has
coordinate bit length \(O(|t|\log n)\), since \(U,V\) have entries \(0,\pm1\).
The arithmetic and output sizes are therefore polynomial in the input.
The exact final identity \(W^{\mathsf T}GW=I\) certifies the answer.

For arbitrary invariant \(G\), the same strictly decreasing step terminates,
but this argument gives neither a polynomial step bound nor an optimum
retention theorem at its terminal form. In particular, local minimality
against these two unit steps must not be substituted for a proved reduction
theorem covering arbitrary units, nonunit shortest vectors, affine targets,
and nonfree modules.

In fact local minimality against these two steps does not suffice even for
metrics isometric to the standard coefficient lattice. At degree eight let
\(F=I+J+J^2\), an integral scalar unit, and let
\(C=F^{-3}U^3\). Then \(C^{\mathsf T}C\) has first row

\[
(141,-44,-89,126,0,-126,89,44).
\]

Its common diagonal is 141, whereas its two unit neighbors have diagonals
251 and 299. All its shortest vectors are rotations and signs of

\[
(18,-14,7,0,-7,14,-18,19).
\]

Its lower Schur metric is
\(S=(1499I-1059(K+K^{\mathsf T}))/4039\).
The lower primitive minimum is \(67/4039\), attained at \((3,2,0,-2)\);
each upper optimum has odd-projection energy \(1971/4039\).
An integral congruence taking the numerator form to
\(67I-15(K+K^{\mathsf T})\) certifies this lower minimum by the reduced
quartic argument in [ARITHMETIC_ROUTE.md](ARITHMETIC_ROUTE.md).
Thus a proof using arithmetic normalization must specify more than these
two local unit tests.

**A complete rank-one branch at primitive bound one.** A more general
normalization can be obtained from an existing isometry algorithm, without
claiming a solution to arbitrary unit optimization.

Suppose \(L\) is any rank-one integral \(R_n\)-lattice in the original input
model, and \(v\in L\) has \(q(v)=1\). Irreducibility of \(X^n+1\) implies
that \(v,Jv,\ldots,J^{n-1}v\) are rationally independent. Each has norm one.
Their mutual inner products are integers of absolute value strictly less
than one, by positive definiteness and independence. Thus they are an
orthonormal basis of \(L\otimes\mathbb R\).
Every \(x\in L\) has expansion

\[
x=\sum_{i=0}^{n-1}\langle x,J^iv\rangle J^iv
 \in R_nv.
\tag{13}
\]

Consequently \(L=R_nv\), isometrically for the coefficient metric. Conversely
an \(R_n\)-linear isometry with the coefficient lattice supplies such a vector.
This proves the equivalence even when a free module basis was not supplied.

Theorem 1.5 of
[Lenstra--Silverberg, Testing isomorphism of lattices over CM-orders](https://arxiv.org/pdf/1706.07373)
gives a deterministic polynomial-time algorithm recognizing the standard
trace-metric \(R_n\)-lattice and constructing an isometry when it exists.
Apply it to the input with its Gram matrix multiplied by \(n\): the standard
trace metric on this power-of-two cyclotomic coefficient basis is \(nI\).
The resulting isometry is exactly the coefficient-metric isometry needed
in (13). Constructing the ring multiplication table and its action from
the given \(J\), and this metric rescaling, all have polynomial bit cost.

This is a mathematical corollary of the cited algorithm; no implementation
of that algorithm is claimed in this repository. It gives a complete
rank-one decoder at \(B=1\): report failure if no isometry exists, and
otherwise output the image of \(1\). Integrality excludes any smaller
positive energy. The output is primitive, since its scalar orbit is an
integral basis and its residue modulo \((1-J)L\) is nonzero. At rank one
there is exactly one nonzero residue class.
For \(B>1\), the analogous orbit Gram matrix need not be orthogonal.
Neither (13) nor the standard-lattice isometry theorem supplies the
remaining optimization.

The remaining constructive question is whether a sufficiently strong
arithmetic normalization permits quasipolynomial optimization of (4),
or preparation of (5) with a proved quasipolynomial cost. The conditional
integral term is part of that problem. The exact checker
[scalar_schur.py](../code/experiments/scalar_schur.py) verifies (6)--(10) and replays
the normalization on positive and negative exponents. These finite checks
do not replace the all-dimension argument (11)--(12).
