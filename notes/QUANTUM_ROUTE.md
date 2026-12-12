The target remains uniform quasipolynomial quantum **exact SVP** for the full
integral cyclotomic input model in [Problem.lean](../formalization/Problem.lean).
The calculation below supplies a checked algebraic component, not that algorithm.

Let a finite scalar group \(H\) act on a finite additive coefficient group \(A\).
On \(\mathbb C[A]\), write

\[
V_s|x\rangle=|x+s\rangle,\qquad
U_h|x\rangle=|h\cdot x\rangle,\qquad
U_hV_s=V_{h\cdot s}U_h.
\]

The trivial scalar sector is the orthogonal projection

\[
P=\frac1m\sum_{h\in H}U_h,\qquad m=|H|.
\]

Scalar orientation disappears under compression:

\[
P U_h\rho U_h^*P=P\rho P.
\tag{1}
\]

However, for \(M_s=PV_sP\), the exact composition rule is

\[
\boxed{\quad M_{h\cdot s}=M_s,\qquad
M_sM_t=\frac1m\sum_{h\in H}M_{s+h\cdot t}.\quad}
\tag{2}
\]

In particular, \(M_{-s}=M_s\) whenever negation belongs to \(H\).
These are elementary representation identities; no novelty is claimed.
[ScalarSectors.lean](../formalization/ScalarSectors.lean) proves their unnormalized versions
over an arbitrary ring, including the covariance hypotheses and the exact sum.
The complex Hilbert-space and measurement interpretations are mathematical
specializations, not formalized quantum circuits.

Equation (2) is an orbit-convolution law, rather than the translation law
\(M_sM_t=M_{s+t}\). For a finite, kernel-checked example, take
\(A=(\mathbb Z/3)^2\), \(J(x,y)=(-y,x)\), and \(H=\langle J\rangle\).
In the indicator basis of the zero, axis, and diagonal orbits, for \(s=(0,1)\),

\[
M_s=\begin{pmatrix}
0&1&0\\
1/4&1/4&1/2\\
0&1/2&1/2
\end{pmatrix},\qquad
(M_sM_{-s})_{00}=\frac14\ne1=(M_0)_{00}.
\tag{3}
\]

The basis metric is \(\operatorname{diag}(1,4,4)\).
[ScalarSectorExample.lean](../formalization/ScalarSectorExample.lean) defines the entries by
counting the four actual rotations and proves the failure of the translation
law by Lean kernel reduction. It does not postulate an arbitrary matrix.

[scalar_sectors.py](../code/experiments/scalar_sectors.py) independently checks exact
rational orbit kernels for \((n,q)=(2,2),(2,3),(2,4),(2,5),(4,2),(4,3)\),
including dyadic coefficient moduli. Its 192 product checks verify (2), scalar
invariance, commutativity, and self-adjointness in the orbit-size metric.
[The retained output](../code/experiments/scalar_sectors.json) also records stabilizers;
the action need not be free at an even coefficient modulus. These dense finite
computations are exponential in dimension, not an efficient quantum solver.

For the maximally mixed position state \(I_A/|A|\), projection onto this sector
succeeds with

\[
p=\frac{\operatorname{rank}P}{|A|}
 =\frac{|A/H|}{|A|}\ge\frac1m.
\tag{4}
\]

Thus scalar-orientation removal can have a polynomial postselection cost when
\(m=2n\). Equation (4) alone supplies neither a shortest-vector state nor an
ordinary hidden-translation instance. It is not currently formalized in Lean.

The coherent construction below retains all scalar sectors. An efficient
optimizer using that construction, or using the orbit-convolution structure in
(2), has not been supplied. Discarding a register that distinguishes branches
generally removes the coherence needed for a hidden-shift algorithm.

In particular, any proposed state factory must use the input metric \(G\), not
only its already known scalar action \(J\), and must permit reconstruction of an
**exact** minimizing representative for the affine cosets in
[RAMIFIED_ROUTE.md](RAMIFIED_ROUTE.md). There is no supplied shortest-vector,
hidden-shift, or arbitrary-state oracle.

The published [EDCP algorithm](https://eprint.iacr.org/2025/1046) and its
[author's slides](https://apelletm.pages.math.cnrs.fr/page-perso/documents/charm-workshop/Hansraj.pdf)
give a possible downstream solver, with a displayed modulus-halving sample
budget \(S=(d+1)^{O(h)}\) for coefficient modulus \(Q=2^h\).
For that route, \(d\le\ell^{O(1)}\) and
\(h\le(\log\ell)^{O(1)}\) are sufficient parameter bounds for a
quasipolynomial sample budget in the original input length \(\ell\).
The field conductor \(2^{k+1}\) and coefficient modulus \(Q\) are distinct
parameters. This is an audit of this particular construction, not a lower bound
for EDCP or for lattice algorithms.

Independent approximate copies also obey the elementary hybrid bound

\[
D_{\rm tr}(\rho^{\otimes S},\sigma^{\otimes S})
\le S\,D_{\rm tr}(\rho,\sigma).
\tag{5}
\]

Without a proved robust solver, a sufficient generic per-copy error is
\(O(1/S)\), and the cost of attaining it must be included. Samples with fresh
independent hidden shifts are not automatically samples of a common-shift EDCP
instance.

The exact scalar lift and its shortest-vector recovery maps remain available in
[SCALAR_TOWERS.md](SCALAR_TOWERS.md). Combining them with an efficient coherent
state factory and an exact optimizer remains unproved.

For the full integral input \((G,J)\), put \(m=2^{k+1}=2n\). There is a stronger
orbit fact than merely \(J^m=I\):

\[
v\ne0\quad\Longrightarrow\quad
\operatorname{minimalPeriod}(J,v)=m.
\tag{6}
\]

Indeed the minimal period divides \(2^{k+1}\), whereas it cannot divide
\(2^k\), since \(J^{2^k}v=-v\ne v\).
[ScalarOrbit.lean](../formalization/ScalarOrbit.lean) proves (6), injectivity of the
\(m\) scalar iterates, exact energy preservation, and preservation of shortest
vectors for the original input type. No coefficient orthogonality or free
module basis is assumed.

For \(\omega=e^{2\pi i/m}\), define

\[
P_a=\frac1m\sum_{h=0}^{m-1}\omega^{-ah}U^h,\qquad
|v;a\rangle=\frac1{\sqrt m}\sum_{h=0}^{m-1}
\omega^{-ah}|J^hv\rangle\quad(v\ne0).
\tag{7}
\]

Equation (6) gives \(\langle v;a|v;a\rangle=1\),
\(U|v;a\rangle=\omega^a|v;a\rangle\), and
\(E|v;a\rangle=q_G(v)|v;a\rangle\), where \(E\) is the diagonal energy
operator. On the space spanned by **nonzero** lattice points, every scalar sector
therefore has lowest energy \(\lambda_1(L)^2\). This is an existence statement
about eigenvectors; preparing one with an unknown shortest \(v\) remains the
optimization problem. The Hilbert-space statements in (7) are not Lean proofs.

The coherent sector transform has the explicit circuit

\[
C=(F_m^*\otimes I)\left(\sum_h|h\rangle\!\langle h|\otimes U^h\right)
  (F_m\otimes I),\qquad
W|\psi\rangle=C(|0\rangle|\psi\rangle)
 =\sum_a|a\rangle P_a|\psi\rangle.
\tag{8}
\]

Here \(W^*W=I\). Retaining the off-diagonal blocks
\(B_s^{ab}=P_aV_sP_b\) restores the exact translation composition:

\[
\sum_b B_s^{ab}B_t^{bc}=B_{s+t}^{ac}.
\tag{9}
\]

The middle sum is essential. A single-sector compression obeys (2).
The general algebraic identity (9), for an explicit complete family of
idempotents, is checked as `coherent_composition` in
[ScalarSectors.lean](../formalization/ScalarSectors.lean). The construction of the complex
Fourier projectors and their Hilbert-space properties is not formalized there.
[coherent_sectors.py](../code/experiments/coherent_sectors.py) constructs (8) from the
actual Fourier and controlled-permutation matrices, with exact amplitudes in
\(\mathbb Q(i)\), for a degree-two, rank-two finite model over
\(\mathbb Z/3\). Its metric is

\[
q(u,w)=2(\|u\|^2+\|w\|^2)
 +2\bigl(u_0(w_0+w_1)+u_1(-w_0+w_1)\bigr).
\]

The [retained exact computation](../code/experiments/coherent_sectors.json) verifies
unitarity in dimension \(324=4\cdot3^4\), the sector resolution, all 16
identities (9), and commutation with the metric. The 24 finite shortest positions
give multiplicity six in each sector. This is a finite simulation, not a quantum
circuit complexity proof or a shortest-vector state factory.

For a general integral \(J\), reducing coordinates modulo \(Q\) and evaluating
\(q_G\) on centered representatives need not preserve the metric under \(J\).
There is an explicit alternative with exact integer arithmetic. For an integer
box \(\mathcal B_B=\{x:\|x\|_\infty\le B\}\), set

\[
S_B=\bigcup_{0\le h<m}J^h\mathcal B_B,
\qquad
\widehat J_B(x)=
\begin{cases}Jx&x\in S_B,\\x&x\notin S_B.\end{cases}
\tag{10}
\]

Its inverse uses \(J^{m-1}\) on \(S_B\) and fixes its complement. Membership is
decidable by the explicit \(m\) tests
\(\exists h<m:\|J^hx\|_\infty\le B\). Thus

\[
\widehat J_B^m=I,\qquad
q_G(\widehat J_Bx)=q_G(x).
\tag{11}
\]

[OrbitCircuit.lean](../formalization/OrbitCircuit.lean) proves support invariance, both
inverse identities, periodicity, and energy preservation, then instantiates the
explicit permutation `scalarBoxPermutation` for the full \((G,J)\) input.
It is a reversible permutation of encoded points; additivity is not asserted.

The following finite-size bounds are mathematical estimates, not Lean circuit
complexity theorems. For \(D=rn>0\), let \(M=\max_{ij}|G_{ij}|\ge1\) and take
\(B=D!(M+1)^D\). Every shortest vector lies in \(\mathcal B_B\), since, with
\(U_0=\min_iG_{ii}\),

\[
x_i^2\le U_0(G^{-1})_{ii}
\le(D-1)!M^D\le B^2
\quad\text{when }q_G(x)\le U_0.
\tag{12}
\]

Put \(K=\max_{0\le h<m}\|J^h\|_\infty\). Then
\(S_B\subseteq\mathcal B_{BK}\), and (10) restricts to a permutation of that
finite ambient box, fixing points outside \(S_B\). The bit lengths of \(B,K\)
and the arithmetic in its membership tests are polynomial in the original
input length: \(m\le2D\), and the matrix powers have exponents below \(m\).
Evaluating the forward and inverse maps therefore admits polynomial-size
reversible arithmetic implementations without listing \(S_B\).

This supplies a finite, metric-preserving scalar action for (8). It does not
give a quasipolynomial preparation of its shortest-energy sector states.

The subsequent [state-preparation construction](STATE_PREPARATION.md) gives an
explicit coherent reference sampler on this finite region and an optimization
path with a testable, presently unproved spectral-gap requirement.

A separate [coherent phase-state tower](PHASE_TOWER.md) gives an explicit
deterministic scalar-extension operation. Coarse modular-difference measurement
retains even/odd coherence, and a known dual-label update makes every outcome
valid. It transports a common secret by \(s\mapsto(s,0)\) and uses exactly
\(2^k\) input copies through \(k\) levels. The initial metric-dependent
optimum-hiding samples remain unconstructed.

The [small-modulus recovery theorem](SMALL_MODULUS_RECOVERY.md) now
specifies a sufficient finite target for that source. Under the primitive
promise, a common hidden value of \((1-J)v\bmod QL\) at a power-of-two
modulus \(Q=O(\sqrt{rn})\) suffices to recover a bounded vector by a
quasipolynomial quantum algorithm. Large input coordinates do not force
a large modulus. Ordinary scalar-orbit phase samples convert to the
required vector-dihedral samples by retaining adjacent-pair coherence.
Producing the common short residue with sufficient probability remains
the missing step.
