The fixed inherited-Gram product cone in equation (4) of
[TENSOR_CERTIFICATE_ROUTE.md](TENSOR_CERTIFICATE_ROUTE.md) needs degree
linear in the field degree on the family below. The inputs have ring
rank one, are nonfree and ordinarily indecomposable, and satisfy the
strict primitive promise. Thus polylogarithmic degree cannot make that
particular cone complete, even with every odd covector available.
This does **not** exclude the broader bounded-region SOS hierarchy,
freedom to change a polynomial Gram representation, or an exact-SVP
algorithm using another tensor operation.

Use the certified degree-32 base \((L_0,G_0,J_0)\) from
[ODD_DUAL_BOUNDARY.md](ODD_DUAL_BOUNDARY.md). The required facts are

\[
\begin{gathered}
\det G_0=1,\qquad \lambda_1(L_0)^2=3,\qquad
\lambda_1((1-J_0)L_0)^2=4,\\
\ell\equiv\operatorname{diag}G_0\pmod2
\quad\Longrightarrow\quad
\ell^{\mathsf T}G_0^{-1}\ell\ge16.
\end{gathered}
\tag{1}
\]

The final statement is the independently certified characteristic
minimum, not a conjecture about Gaussian products. The base ideal
class has exact order seventeen.

Let \(d\ge4\) be a power of two, \(D=N=32d\), and put
\(L_d=L_0^{\oplus d}\), \(G_d=\operatorname{diag}(G_0,\ldots,G_0)\).
Define the **upper block-cyclic** scalar action

\[
J(x_0,\ldots,x_{d-1})=(J_0x_{d-1},x_0,\ldots,x_{d-2}).
\]

Then \(J^N=-I\), \(J^{\mathsf T}G_dJ=G_d\), and \(L_d\)
has rank one over \(R_N=\mathbb Z[\zeta_{2N}]\). It is the
scalar extension of the base ideal. It remains nonfree: if extension
made the ideal principal, its relative ideal norm would make the
\(d\)-th power of the base class principal, contradicting its order
seventeen and \(\gcd(d,17)=1\).

Write \(q_d(x)=x^{\mathsf T}G_dx\), \(\Pi=I-J\), and
\(K_d=\Pi L_d\). Its index in \(L_d\) is two. The map
\(q_d\bmod2\) is a nonzero additive functional and vanishes on
\(K_d\), so

\[
K_d=\{x:q_d(x)\text{ even}\},\qquad
\lambda_1(K_d,q_d)^2=4.
\tag{2}
\]

For the equality, the lower bound follows from the base minimum
three and even energy. A base kernel vector of energy four, embedded
in one block, attains it. Choose the nonzero primitive class
\(C_d=L_d\setminus K_d\).

The input metric for the counterexample is

\[
H_d=16G_d+\Pi^{\mathsf T}G_d\Pi
   =18G_d-G_dJ-J^{\mathsf T}G_d.
\tag{3}
\]

A \(q_d\)-minimum has energy three and is supported in one block.
It is orthogonal to its \(J\)-translate for \(q_d\), so its
\(H_d\)-energy is \(16\cdot3+6=54\). Every other nonzero point
has \(q_d\ge4\), and its nonzero \(\Pi\)-image belongs to
\(K_d\); its \(H_d\)-energy is at least \(16\cdot4+4=68\).
For a nonzero kernel point both terms have the same lower bounds.
Consequently

\[
\min_{C_d}q_{H_d}=54,
\qquad \lambda_1(K_d,H_d)^2\ge68.
\tag{4}
\]

In particular \(B=52\) is a promised negative primitive threshold.

These metrics are not orthogonal lifts removable by the released
decomposition procedure. Choose a base minimum \(v\), supported
in one block. For \(d\ge4\), the three vectors \(v,Jv,J^2v\)
occupy different \(G_d\)-orthogonal blocks. Equation (3) gives
\(\langle v,Jv\rangle_{H_d}=-3\). Every \(J^av\) has energy
54, and consecutive orbit vectors have this same nonzero pairing.
Their rational span is all of \(L_d\otimes\mathbb Q\), by
irreducibility of \(X^N+1\). In an orthogonal lattice decomposition
each energy-54 vector belongs to one component; otherwise its two
nonzero components would contribute at least 108. The connected
spanning orbit therefore lies in one component. Thus \((L_d,H_d)\)
is ordinarily indecomposable.

Let \(\mathcal D_{C_d}\) be all odd covectors for this primitive
class. From (2), each such covector reduces modulo two to
\(\operatorname{diag}G_d\). Each of its \(d\) blocks is therefore
a base characteristic covector in (1). Hence

\[
\ell^{\mathsf T}G_d^{-1}\ell\ge16d=D/2
\qquad(\ell\in\mathcal D_{C_d}).
\tag{5}
\]

Here is an elementary complex-Gaussian test of every degree of the
restricted cone. Let \(Y\) have independent standard proper complex
Gaussian coordinates, normalized by \(\mathbb E|Y_i|^2=1\), and
let \(Z=G_d^{-1/2}Y\). For holomorphic polynomials use the norm
\(\|P\|^2=\mathbb E|P(Y)|^2\). Multiplication by
\(a\cdot Y\) has adjoint
\(\partial_a=\sum_i\bar a_i\partial/\partial Y_i\).
The commutator is \([\partial_a,a\cdot Y]=\|a\|_2^2\), so

\[
\|(a\cdot Y)P\|^2
 =\|\partial_aP\|^2+\|a\|_2^2\|P\|^2
 \ge\|a\|_2^2\|P\|^2.
\tag{6}
\]

The adjoint identity follows directly from the monomial moments
\(\mathbb E[Y^\alpha\bar Y^\beta]
=\mathbf1_{\alpha=\beta}\alpha!\). Iterating (6) and using (5)
gives, for every product of \(k\) odd covectors,

\[
\mathbb E\left|\prod_{j=1}^k\ell_j(Z)\right|^2
 \ge\prod_{j=1}^k\ell_j^{\mathsf T}G_d^{-1}\ell_j
 \ge(D/2)^k.
\tag{7}
\]

This argument uses no real Gaussian product conjecture.

Let \(\mathcal H_{d,k}\) be the literal inherited Gram matrix
on the degree-\(k\) invariant symmetric \(\mathbb Z\)-tensor
lattice of \((L_d,H_d)\). Consider any certificate

\[
\mathcal H_{d,k}-\sum_i a_i c_{P_i}c_{P_i}^{\mathsf T}
 \succeq0,\qquad a_i\ge0,
\quad P_i=\prod_{j=1}^k\ell_{ij},\quad
\ell_{ij}\in\mathcal D_{C_d}.
\tag{8}
\]

A real positive semidefinite matrix is also Hermitian positive
semidefinite on complex vectors. Evaluate (8) at the complex monomial
vector of \(Z\). The inherited tensor Gram gives
\(m_k(Z)^*\mathcal H_{d,k}m_k(Z)=(Z^*H_dZ)^k\), while each
subtracted term gives \(|P_i(Z)|^2\). Also
\(H_d\preceq20G_d\), since \(J\) is a \(G_d\)-isometry.
Using (7),

\[
(D/2)^k\sum_i a_i
 \le\mathbb E(Z^*H_dZ)^k
 \le20^k\mathbb E\|Y\|_2^{2k}
 =20^k(D)_k,
\tag{9}
\]

where \((D)_k=D(D+1)\cdots(D+k-1)\). The last identity follows
by expanding the power and using the same monomial moments.
Arithmetic-geometric mean now yields the explicit cap

\[
\boxed{\left(\sum_i a_i\right)^{1/k}
 \le40\frac{(D)_k^{1/k}}D
 \le40+\frac{20(k-1)}D.}
\tag{10}
\]

For every \(k\le D/2\), this is strictly below 50. Such a
certificate cannot prove \(q_{H_d}>52\), although the true
primitive minimum is 54.

Affine congruence rounding does not repair the gap. The base certificate
has vectors \(v,w\) with \(q_0(v)=3\), \(q_0(w)=4\), and
\(\langle v,w\rangle_{G_0}=1\): take
\(v=J_0^{10}v_0\), with \(v_0\) the stored norm-three witness,
and \(w\) the stored norm-four kernel witness. In \(L_d\), the
three points

\[
v\text{ in block }0,\qquad
v-w\text{ in block }0,\qquad
v\text{ in block }0+w\text{ in block }1
\]

lie in the same \(C_d\) and have \(H_d\)-energies 54, 90 and
124. All \(H_d\)-energies are even, and
\(\gcd(90-54,124-54)=2\). Thus the largest affine energy
progression modulus is exactly two. Rounding the cap in (10) at
\(k\le D/2\) can give at most 50, not a proof of the threshold 52.

The [exact arithmetic replay](../code/experiments/tensor_product_trace_bound.py)
and its [report](../code/experiments/tensor_product_trace_bound.json) check the
base identities, the sharper degree-two trace cap, and finite members
of the family. The proof of the bound for every \(d,k\) is the
mathematical argument above, not an inference from those checks.

This rules out a uniform polylogarithmic-degree completeness theorem
for (8), including on residual indecomposable rank-one inputs. It
does not apply after adding arbitrary Veronese Gram freedom: a matrix
that represents the zero polynomial on real pure powers need not
vanish under complex Hermitian evaluation. It also does not apply to
the full bounded-region SOS certificates with polynomial multipliers
and a ball constraint. Those constructions remain possible routes;
their effective degree, covector-pool and coefficient bounds are
still unproved.
