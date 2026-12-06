# A bounded-condition exact odd-code normal form

The primitive decision problem has a randomized, certifiable reduction
to finding a short odd integer vector in a rational invariant subspace.
The energy has condition number at most 101, the permitted squared
radius is polynomial in the dimension and logarithmic in input length,
and the subspace retains the original field rank. This is a mathematical
normal-form theorem, not an algorithm for finding that vector.

Let the original data be as in [PRIMITIVE_COSET.md](PRIMITIVE_COSET.md):
\(D=rn\), \(J^n=-I\), \(J^{\mathsf T}GJ=G\),
\(K=(1-J)L\), \(C=\delta+K\ne K\), and
\(\lambda_1(K)^2>B\ge1\). Write \(s=a/\sqrt B\), with
\(a=2^{30}(D+1)^8\). Fix constant success confidence for each
construction below; independent retries amplify confidence.

## Two independently certified inputs

The [orbit-frame theorem](GAUSSIAN_ORBIT_FRAME.md) constructs an integer
matrix \(U\), with \(mn\) rows consisting of scalar orbits of
\(m=O(r+\log(D+2))\) valid odd covectors, such that

\[
\frac{mn s^2}{100}G\preceq U^{\mathsf T}U\preceq mn s^2G.
\tag{1}
\]

The [module-generation theorem](EXACT_PARITY_MODULE_GENERATION.md)
constructs an integer matrix \(E\) with \(pn\) rows, including the
anchor orbit, where \(p=O_r(\log(S+2))\) and \(S\) is the full input
bit length. HNF certifies that the orbit differences generate
\(2M^*\), where \(M=K+\mathbb Z\delta\). In particular, globally
for real \(x\),

\[
Ex\in(2\mathbb Z+1)^{pn}\iff x\in C,
\qquad Ex\in(2\mathbb Z)^{pn}\iff x\in K.
\tag{2}
\]

The first equivalence is proved in the generation note. For the second,
even evaluations imply that every element of \(2M^*\) evaluates evenly,
so \(x\in M\); the even anchor character then selects \(K\).

Use the physical cutoff in [EXACT_PARITY_GENERATION.md](EXACT_PARITY_GENERATION.md),
so every row of \(E\) has squared dual norm at most \(s^2DT^2\),
where \(T^2\) is an explicitly specified integer of size
\(O(\log(D+2))\). Cauchy--Schwarz gives

\[
E^{\mathsf T}E\preceq pn s^2DT^2G.
\tag{3}
\]

There is no assumption that the small frame alone generates the dual
module, or that appending arbitrary generation rows preserves (1).

## Combining the frame and the exact arithmetic

Choose the least positive odd integer \(h\) satisfying

\[
h^2m\ge100pDT^2,
\]

and put

\[
A=\begin{pmatrix}hU\\E\end{pmatrix},\quad
N=n(m+p),\quad
\gamma=\frac{h^2mn s^2}{100},\quad W=\operatorname{range}_{\mathbb R}A.
\]

Every row of \(A\) remains a valid odd covector, because \(h\) is odd.
Equations (1)--(3) imply the rational, exactly checkable inequalities

\[
\boxed{\gamma G\preceq A^{\mathsf T}A\preceq101\gamma G.}
\tag{4}
\]

The map \(x\mapsto Ax\) is injective. Since the rows of \(E\) already
supply both equivalences in (2),

\[
\boxed{A(C)=W\cap(2\mathbb Z+1)^N,\qquad
       A(K)=W\cap(2\mathbb Z)^N.}
\tag{5}
\]

This is an exact global identity. It is stronger than the necessary
inequalities \(|\ell(x)|\ge1\).

In particular, \(W\cap\mathbb Z^N=\tfrac12 A(K)\), which generally
strictly contains \(A(L)\). Do not identify the canonical
\((1-\mathcal S)\)-kernel of this enlarged integer intersection with
\(A(K)\). The inherited promise below is on the even subcode in (5),
not a newly proved primitive-kernel promise for the enlarged lattice.

## An explicit rational metric with condition number at most 101

All the following matrices are computable by exact rational algebra:

\[
F=(A^{\mathsf T}A)^{-1}A^{\mathsf T},\qquad P=AF,
\qquad
Q=\gamma F^{\mathsf T}GF+(I-P).
\tag{6}
\]

Here \(FA=I\) and \(P\) is the ordinary Euclidean orthogonal
projector onto \(W\). For \(y=Ax\),

\[
y^{\mathsf T}Qy=\gamma q(x).
\tag{7}
\]

On \(W\), equation (4) puts the eigenvalues of \(Q\) in
\([1/101,1]\). On \(W^\perp\), \(Q=I\). Thus

\[
\boxed{\frac1{101}I\preceq Q\preceq I.}
\tag{8}
\]

The original decision problem is exactly

\[
\boxed{\exists y\in W\cap(2\mathbb Z+1)^N:
                  y^{\mathsf T}Qy\le H,\qquad H=\gamma B.}
\tag{9}
\]

Every nonzero point of \(W\cap(2\mathbb Z)^N\) has energy greater
than \(H\), by the original kernel promise. A solution is recovered
by \(x=Fy\), whose membership and energy can also be checked in the
original input.

The permitted radius is polynomially bounded numerically. Minimality
of the odd integer \(h\) gives

\[
h^2m\le200pDT^2+8m,
\qquad
H=\frac{h^2mn a^2}{100}
 \le n a^2\left(2pDT^2+\frac{2m}{25}\right).
\tag{10}
\]

In particular, \(\|y\|^2\le101H\) on the feasible ellipsoid. For
fixed \(r\), \(N=O_r(D\log(S+2))\), and \(H\) is bounded by a
fixed polynomial in \(D\) times \(\log(S+2)\). This numerical
bound is independent of the original threshold's magnitude and metric
condition. Rational entries still have polynomial bit length in
\(S\); their denominators are not bounded just in \(D\).

The condition-number bound does not give a constant separation between
energy values. On the code, energies are \(\gamma q(x)\), and
\(\gamma=h^2mn a^2/(100B)\) can be exponentially small in the bit
length of \(B\). Exact rational comparison still has polynomial bit
cost. A quantum spectral or filtering argument must account for this
spacing; no efficient energy amplification follows from (8).

In an explicit arithmetic model, exact value and threshold circuits
can instead avoid a numerical inverse-gap cost: the original integral
quadratic form and rational scaling can be evaluated with polynomial
bit arithmetic. The [phase-circuit ledger](QUANTUM_LOCAL_GAUSS_BOUNDARY.md)
makes this distinction explicit. That removes binary precision as an
independent obstacle for those arithmetic circuits; it supplies no
low-energy overlap or general minimum-finding bound.

## Scalar equivariance and the remaining algorithmic problem

For an orbit block with coordinates
\(\ell(x),\ell(Jx),\ldots,\ell(J^{n-1}x)\), define the signed
permutation

\[
\mathcal S(y_0,\ldots,y_{n-1})=(y_1,\ldots,y_{n-1},-y_0).
\]

Let \(\mathcal S\) act this way on every block of \(A\). Then

\[
AJ=\mathcal S A,\quad F\mathcal S=JF,\quad
\mathcal S^n=-I,\quad
\mathcal S^{\mathsf T}Q\mathcal S=Q.
\tag{11}
\]

The first identity is the definition of the orbit rows. The second
holds because \(F\) is the inverse of \(A\) on \(W\) and vanishes
on its invariant orthogonal complement. The remaining identities
follow from the signed permutation and the input metric invariance.
Thus the rational subspace \(W_{\mathbb Q}=\operatorname{im}_{\mathbb Q}A\), whose real scalar extension is \(W\), has field rank \(r\).
The ambient space has ring rank \(m+p\), which grows with input size;
it must not silently replace the fixed-rank subspace in a theorem.

A block negacyclic Fourier transform diagonalizes \(\mathcal S\),
so each conjugate frequency sees a subspace of complex dimension
\(r\) inside \(\mathbb C^{m+p}\). The exact odd-integer constraint
couples those frequencies. That coupling is the remaining task:
construct a quasipolynomial quantum low-energy search or exact decision
method for (9), with its state preparation and success probability
proved. Efficient Fourier transformation, constant metric condition,
and a polynomial radius do not alone supply that method.

This normal form avoids the central-strip SOS obstruction by retaining
exact integer levels. It does not refute that obstruction or establish
the desired exact-SVP theorem. No new Lean formalization is claimed.

## Optional smaller ambient ring rank

The audited frame and generation bounds also permit trading constant
conditioning for polynomial conditioning. The
[small-seed frame](GAUSSIAN_ORBIT_FRAME.md) uses \(m=2r+2\) seeds and
supplies rational bounds \(\alpha G\preceq U^{\mathsf T}U\preceq\beta G\)
with \(\beta/\alpha<2^{26}D^4\), where
\(\alpha=ns^2t^2/64\) and \(t=1/(100D)\).
The [odd-prime generation refinement](EXACT_PARITY_MODULE_GENERATION.md)
needs only \(p=O(r+\log(S+2)/\log n)\) seeds at fixed confidence.

Put \(\eta=pn s^2DT^2\). Choose the least positive odd \(h\) with
\(h^2\alpha\ge\eta\), and use the same stacked map
\(A=\begin{pmatrix}hU\\E\end{pmatrix}\).
Its frame ratio is at most \(1+\beta/\alpha\).
Set \(\gamma=h^2\alpha\), and construct \(Q\) by (6).
Then its condition is polynomial in \(D\), and

\[
H=\gamma B\le (2\eta+8\alpha)B
=2pn a^2DT^2+\frac{na^2t^2}{8}.
\]

The ambient ring rank is now
\(O(r+\log(S+2)/\log n)\), bounded for fixed \(r\) when
\(S\) is polynomial in \(n\). Exact HNF and frame certificates
still give failure detection, so independent constant-confidence
attempts amplify reliability without enlarging the accepted output.

The [canonical scalar restoration](CANONICAL_CONDITIONED_MODULE.md)
identifies this code with a saturated primitive module too; its scalar
metric distortion adds at most a factor \(n^2\). These quantitative
rank and conditioning bounds do not yet solve its low-energy search.
