There is an explicit efficient quantum unitary implementing the
two-factor Galois tensor split in canonical coefficient coordinates.
Its integral compatibility condition has modulus \(n\), even though
the compatibility index is exponentially large. This is a concrete
Butson-style operation. It does not prepare an unknown shortest-vector
state or prove a quasipolynomial SVP algorithm.

Put \(R=\mathbb Z[\zeta_{2n}]\), with \(n\) a power of two,
and index \(\operatorname{Gal}(K/\mathbb Q)\) by odd residues
\(g\bmod2n\). The integral map is

\[
\Phi:R\otimes_{\mathbb Z}R\longrightarrow\bigoplus_g R,
\qquad \Phi(a\otimes b)_g=a\,g(b).
\]

In the coefficient basis, its columns are indexed by \((i,j)\),
\(0\le i,j<n\), and rows by \((g,k)\). Write
\(i+gj=k+n\epsilon\bmod2n\), with \(0\le k<n\) and
\(\epsilon\in\{0,1\}\). Then

\[
\Phi_{(g,k),(i,j)}=(-1)^\epsilon,
\]

and all other entries in that \(g\)-block are zero. For normalized
coefficient metrics, the tensor trace identity gives

\[
\boxed{\Phi^{\mathsf T}\Phi=nI,\qquad
       \Phi^{-1}=\Phi^{\mathsf T}/n.}
\tag{1}
\]

Equivalently, the proof below factors \(U=\Phi/\sqrt n\) into
unitaries and proves (1). The weighted metric identity for arbitrary
rank-one invariant forms and the distinction between ordinary tensors
and same-field powers are in [TENSOR_ETALE_TRACE.md](TENSOR_ETALE_TRACE.md).

Define the negacyclic Fourier transform

\[
F_{t,i}=n^{-1/2}\exp\!\left(\frac{\pi\mathrm i}{n}(2t+1)i\right),
\qquad0\le t,i<n.
\]

This is an ordinary \(n\)-point QFT composed with the diagonal phase
\(\exp(\pi\mathrm i i/n)\). Define a permutation of the two
frequency registers by

\[
P:(t,s)\longmapsto(g,t),\qquad
g=(2s+1)(2t+1)^{-1}\pmod{2n}.
\tag{2}
\]

The inverse exists since the factors are odd. It is a bijection:
\(2s+1=(2t+1)g\bmod2n\) reconstructs \(s\). The \(g\)
register stores \((g-1)/2\), so both registers have \(\log_2n\)
qubits. The exact factorization is

\[
\boxed{U=(I\otimes F^\dagger)P(F\otimes F).}
\tag{3}
\]

Indeed, the \(((g,t),(i,j))\) entry of
\((I\otimes F)\Phi/\sqrt n\) is
\(n^{-1}\exp(\pi\mathrm i(2t+1)(i+gj)/n)\), including the
negacyclic sign. In \(P(F\otimes F)\), the corresponding entry is
\(n^{-1}\exp(\pi\mathrm i((2t+1)i+(2s+1)j)/n)\).
They agree by (2). This proves (3) without an assumed lattice-state
preparer.

Reversible arithmetic computes the odd modular inverse and permutation
in time polynomial in \(\log n\). Power-of-two QFTs and the displayed
phases give an operator-norm \(\varepsilon\)-approximation using a
number of elementary gates polynomial in
\(\log n\) and \(\log(1/\varepsilon)\). The identities are exact
with the displayed ideal roots-of-unity phase gates. No exact finite
universal gate-set synthesis is asserted for arbitrary phase orders.

The integral image follows directly from (1):

\[
\boxed{y\in\Phi(R\otimes R)
\iff \Phi^{\mathsf T}y\equiv0\pmod n.}
\tag{4}
\]

Thus the cokernel exponent divides \(n\). Its order is
\(n^{n^2/2}\), obtained by taking determinants in (1); the large
order does not itself require rejection or enumeration. Linear
congruence membership and uniform finite code/coset states can be
handled by integer normal forms and reversible finite arithmetic.
This does not prepare the same code with a short-energy bias.

For \(k\) factors, apply the two-factor operation repeatedly to an
accumulator coefficient register and the next factor. There are
\(n^{k-1}\) Galois branches, and

\[
\Phi_k^{\mathsf T}\Phi_k=n^{k-1}I,\qquad
y\in\operatorname{im}\Phi_k
\iff\Phi_k^{\mathsf T}y\equiv0\pmod{n^{k-1}}.
\]

The normalized unitary uses polynomially many gates in
\(k,\log n,\log(1/\varepsilon)\), with errors distributed among
the \(k-1\) operations. For \(k=O(\log n)\), the component
count is quasipolynomial and the glue has \(O((\log n)^2)\) modulus
bits. This is an algebraic/circuit resource bound, not an optimization
bound.

Encoding is essential. Equation (3) acts on an **amplitude-encoded**
coefficient vector in the canonical index registers:
\(\sum_{i,j}x_{ij}|i,j\rangle/\|x\|\). It is not automatically a
map from an integer lattice-point label \(|v\rangle\) to a state
encoding an unknown optimum. Preparing that amplitude state when
\(x\) is an unknown shortest tensor remains unprovided. Distinctly,
the coordinate-register map \(|x\rangle\mapsto|\Phi x\rangle\)
is reversible by (1) on its integral image and costs polynomial time
in the explicit coordinate dimension and bit length. It transports an
existing point distribution without increasing its short-point mass.

For nonfree ideals \(I,J\), the integral map becomes
\(I\otimes_{\mathbb Z}J\to\bigoplus_g I\,g(J)\).
Its compatibility still has exponent dividing \(n\): the primitive
idempotent of the \(g\)-component is
\(e_g=n^{-1}\sum_{j<n}g(\zeta)^{-j}\otimes\zeta^j\), so
\(ne_g\in R\otimes R\), and multiplication by these elements
preserves \(I\otimes J\). But conversion between these modules'
given integral bases and canonical coefficient coordinates is not
automatically unitary or cheap in condition number. The same caveat
applies to arbitrary invariant metrics: the coefficient-space quantum
norm in (3) is not the input lattice's physical metric. Such
conversions and their precision must be accounted for by any SVP
algorithm using this split.

The [compact replay](../code/experiments/tensor_quantum_split.py) and
[report](../code/experiments/tensor_quantum_split.json) verify exact integer
orthogonality, the integral index, the frequency bijection and all
formal phases modulo \(2n\) at degrees two, four and eight. No
floating-point decisions, unknown-vector preparation, or SVP oracle
are used. The outstanding algorithmic step is still to optimize the
energy while retaining the integral glue and the required tensor
structure.
