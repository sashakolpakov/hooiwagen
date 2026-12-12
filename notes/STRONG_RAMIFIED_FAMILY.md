# Exact shortest vectors in a certified strong-edge shell

The following polynomial-time subclass algorithm is a mathematical proof,
independently audited by the architect. It is not a uniform normalization
theorem for arbitrary cyclotomic module lattices. The closed family formulas
in this note are not Lean-formalized; the general image-search interface
has a separate [Lean proof](../formalization/RamifiedShell.lean).
It includes dense perturbations and an exact primitive-coset decoder under
the strict kernel promise. No quantum state preparation is required.

## Presentation and the root-shell theorem

Let \(n\ge4\) be a power of two, \(r\ge1\), \(D=rn\), and
\(R=\mathbb Z[X]/(X^n+1)\). In a supplied free coefficient basis of
\(R^r\), let \(J\) be block-diagonal negacyclic shift. Put
\[
 A=I+J,\qquad \Pi=I-J.
\]
Suppose the supplied rational symmetric matrices and scalars satisfy
\[
 G=aA^{\mathsf T}A-H,\qquad
 0\preceq H\preceq bI,\qquad
 a>0,\quad b\ge0,\quad a\ge bn^2/2.
 \tag{1}
\]
For the cyclotomic setting also require \(J^{\mathsf T}HJ=H\), so
\(G\) is invariant. The integral case additionally requires \(G\) to
have integral entries. The optimization proof itself only needs the
rational conditions (1).

Let \(\mathcal Y\) consist of all vectors supported in one module block
and of the form
\[
 y=\epsilon e_i+\eta e_j,\qquad i<j,\quad
 \epsilon,\eta\in\{-1,1\}.
 \tag{2}
\]
Then \(|\mathcal Y|=2rn(n-1)\), and
\[
 \boxed{\quad
 \lambda_1(\mathbb Z^D,G)^2
   =\min_{y\in\mathcal Y}q_G(A^{-1}y).
 \quad}
 \tag{3}
\]
Every displayed candidate \(A^{-1}y\) is an integral vector whose
coefficients belong to \(\{0,1,-1\}\).

Indeed, on each block,
\[
 A^{-1}=\frac12\sum_{k=0}^{n-1}(-J)^k.
 \tag{4}
\]
Its entries are all \(\pm1/2\), so its Frobenius norm squared is
\(n^2/4\). Consequently, blockwise and then on their orthogonal sum,
\[
 \|x\|^2\le(n^2/4)\|Ax\|^2,
 \qquad
 q_G(x)\ge(a-bn^2/4)\|Ax\|^2
          \ge(a/2)\|Ax\|^2.
 \tag{5}
\]
In particular \(G\) is positive definite.

The image of \(A\) on each coefficient block is
\[
 D_n=\{y\in\mathbb Z^n:\textstyle\sum_i y_i\equiv0\pmod2\}.
 \tag{6}
\]
Containment follows modulo two, and equality follows from
\(|\det(I+J_n)|=2\). Thus every nonzero \(y=Ax\) has even positive
squared coefficient norm. The vectors of norm squared two are precisely
(2): a norm-one contribution in either of two distinct blocks would
violate (6) in each block. Every other nonzero \(y\) has norm squared
at least four and hence \(q_G(x)\ge2a\) by (5).

For every \(y\in\mathcal Y\), its preimage is integral by (6), and
\[
 q_G(A^{-1}y)=2a-q_H(A^{-1}y)\le2a.
 \tag{7}
\]
The inverse formula (4) shows that these preimages have coefficients
zero or \(\pm1\). Therefore a global minimizer occurs among them,
including the possible equality case at energy \(2a\). This proves (3).
The perturbation \(H\) may have dense entries between module blocks;
the inequalities (5)--(7) already account for them.

## A specified primitive coset

Both \(A\mathbb Z^D\) and \(\Pi\mathbb Z^D\) equal \(D_n^r\).
Write
\[
 K=\Pi\mathbb Z^D,\qquad C=\delta+K,\quad\delta\notin K,
\]
and suppose the task supplies a bound \(B\ge0\) with
\[
 \lambda_1(K,G)^2>B.
 \tag{8}
\]
The coset is encoded by the \(r\) coefficient-sum parities of
\(\delta\). Compute all candidates in (3), retain those with the same
parity vector, and test their exact energies against \(B\).
This decides whether \(C\) contains a point of energy at most \(B\),
and in the positive case returns the exact minimum in \(C\).

To verify the energy cutoff used here, take a single block and
\[
 w=A^{-1}(e_0+e_2)
   =\sum_{i=2}^{n-1}(-1)^i e_i.
 \tag{9}
\]
Its coefficient sum is even, so \(w\in K\setminus\{0\}\), and
\(q_G(w)\le2a\). Thus (8) implies \(B<2a\). Every feasible
point then has \(\|Ax\|^2<4\) by (5), and is one of the enumerated
candidates. This argument uses \(n\ge4\).

Without the kernel promise, (3) is still a global exact-SVP algorithm.
It does not assert that a minimum in every specified affine coset is
always on this shell: a coset with nonzero parities in several blocks,
for example, has no candidate of type (2).

## Closed scalar formula and exact kernel gap

For ring rank one, take positive integers \(\delta,a\) satisfying
\(a\ge\delta n^2/2\), and set
\[
 G=(2a-\delta)I+a(J+J^{\mathsf T})
   =aA^{\mathsf T}A-\delta I.
 \tag{10}
\]
This is outside the elementary coefficient-dominance condition
\(2a-\delta\ge2a\). Nevertheless its minima have the exact formulas
\[
 m=2a-\delta(n-1),\qquad
 \lambda_1(R,G)^2=m,\qquad
 \lambda_1(\pi R,G)^2=m+\delta,
 \quad\pi=1-X.
 \tag{11}
\]

To prove the formulas, write \(y=Ax\), so
\[
 q_G(x)=a\|y\|^2-\delta\|x\|^2.
\]
If \(\|y\|^2\ge4\), (5) gives \(q_G(x)\ge2a\).
If \(\|y\|^2=2\), then \(x\) is a signed sum of two distinct
columns of (4). Its coefficients are zero or \(\pm1\), and at least
one coefficient is zero: otherwise those two columns would agree up
to sign, contradicting invertibility. Hence \(\|x\|^2\le n-1\).
This bound is attained by
\[
 v=\sum_{k=1}^{n-1}(-J)^k e_0,
 \qquad Av=e_0-e_1,\qquad \|v\|^2=n-1.
 \tag{12}
\]
Its coefficient sum is odd, so it is primitive, and \(q_G(v)=m\).

For \(x\in\pi R\), the coefficient sum is even. In the norm-two
shell, \(\|x\|^2\equiv\sum_i x_i\pmod2\), so
\(\|x\|^2\le n-2\). The vector (9) attains this bound and has
energy \(2a-\delta(n-2)=m+\delta\). All other shells cost at least
\(2a>m+\delta\), proving (11). Thus bound \(B=m\) gives a strict
primitive-kernel gap exactly \(\delta\).

## Algorithmic scope and bit cost

Given (1), verify the Gram identity, invariance if needed, the scalar
inequality, and positive semidefiniteness of \(H\) and \(bI-H\) by
exact rational linear algebra. Enumerate (2), form its integral
preimages using (4), evaluate their rational energies, and select a
minimum. Primitive filtering uses only \(r\) binary parities.
There are \(O(rn^2)\) candidates, each with coefficients zero or
\(\pm1\). Even dense energy evaluation gives a number of arithmetic
operations polynomial in \(D\). All rational intermediate bit lengths
and the exact certification cost are polynomial in the supplied input
bit length. The scalar formula (11) needs only \(O(n)\) output
coefficients and integer arithmetic polynomial in \(\log a+\log\delta\).

These statements assume the displayed coefficient presentation and
certificate. A supplied integral unimodular transport from another
basis can be verified and used, but no algorithm finding such a
presentation for every input is claimed. In particular, the theorem
does not silently impose freeness on arbitrary input modules, establish
a universal strong-edge normalization, or close the full exact-SVP
objective. Generalizations using an arbitrary supplied scalar-action
matrix use the metric and binary quotient certificates proved in
[RAMIFIED_SHELL.md](RAMIFIED_SHELL.md). That result supplies exact optimization
in every specified primitive class under its conditioning hypothesis,
without the strict kernel promise used in the root-shell shortcut above.
