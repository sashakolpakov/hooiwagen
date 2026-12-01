The target is still worst-case exact SVP for the full integral \((G,J)\) input,
with fixed module rank and growing power-of-two field degree. This file supplies
an explicit reference-state construction and a candidate optimization path. Its
quasipolynomial gap bound is **unproved**. No shortest-vector oracle is assumed.

A separate [Gibbs sampler construction](GIBBS_FACTORY.md) now supplies a checked
rejection kernel using certified energy shifts. Its norm-97 example has explicit
acceptance bounds; a uniform quasipolynomial bound remains unproved. The same
analysis distinguishes independent thermal draws from common-secret phase copies.

Write \(D=rn\), \(n=2^k\), \(m=2n\), and use the finite scalar-closed search
region from [QUANTUM_ROUTE.md](QUANTUM_ROUTE.md):

\[
\mathcal B=\{x\in\mathbb Z^D:\|x\|_\infty\le B\},\quad
N=|\mathcal B|,\quad
S=\bigcup_{h=0}^{m-1}J^h\mathcal B,\quad S^\times=S\setminus\{0\}.
\]

The stated choice \(B=D!(1+\max_{ij}|G_{ij}|)^D\) contains every shortest vector.
Its correctness and bit bounds are mathematical estimates, not Lean theorems.
The exact reversible scalar action and its energy identity are checked in
[OrbitCircuit.lean](lean/OrbitCircuit.lean).

Define the computable overlap

\[
c(x)=\#\{h<m:J^{-h}x\in\mathcal B\}.
\]

It requires \(m\le2D\) integer matrix-vector tests, and

\[
x\in S\iff1\le c(x)\le m,\qquad |S|\ge N.
\tag{1}
\]

Start with the product box state \(|\mathcal B\rangle=N^{-1/2}\sum_{x\in\mathcal B}|x\rangle\).
The scalar Fourier circuit, postselected at ancilla zero, gives

\[
P_0|\mathcal B\rangle=\frac1{m\sqrt N}\sum_{x\in S}c(x)|x\rangle.
\tag{2}
\]

Compute \(c(x)\), apply an acceptance rotation of amplitude \(1/c(x)\),
uncompute the overlap register, and reject \(x=0\). The accepted branch is

\[
\frac1{m\sqrt N}\sum_{x\in S^\times}|x\rangle,
\qquad
p_{\rm acc}=\frac{|S|-1}{m^2N}
\ge\frac{N-1}{m^2N}\ge\frac2{3m^2}.
\tag{3}
\]

Here \(D,B\ge1\), hence \(N\ge3\). No enumeration of \(S\) or knowledge of its
cardinality is needed by this procedure. Heralded retries have polynomial
expected cost; polynomially many retries suffice for bounded failure
probability. Rotation synthesis and arithmetic precision must be included in
a circuit implementation.

[UniformUnion.lean](lean/UniformUnion.lean) defines the actual finite union and
overlap count. It proves positivity exactly on the union, the lower cardinality
bound, and the corrected coefficient and mass identities. It does not formalize
the quantum gates or their complexity.

For \(x\in S^\times\), compute

\[
\operatorname{can}(x)=\min_{\rm lex}\{J^hx:h<m\},\qquad
x=J^{h(x)}\operatorname{can}(x),\quad0\le h(x)<m.
\]

The exponent is unique by the checked full-orbit theorem in
[ScalarOrbit.lean](lean/ScalarOrbit.lean). Apply the diagonal phase
\(\omega^{-a h(x)}\), \(\omega=e^{2\pi i/m}\), to the accepted state. This gives

\[
\boxed{\quad
|\Phi_a\rangle=\frac1{\sqrt{|S^\times|}}
\sum_{x\in S^\times}\omega^{-a h(x)}|x\rangle
=\frac1{\sqrt{|S^\times|/m}}
\sum_{u\in S^\times/\langle J\rangle}|u;a\rangle,
\quad U_J|\Phi_a\rangle=\omega^a|\Phi_a\rangle.
\quad}
\tag{4}
\]

Thus the reference state can occupy any desired scalar character, including a
nontrivial one, without a shortest-vector input. All searches in canonicalization
have only \(m\) terms of polynomial bit length. For a coherent preparation and
its inverse, the success lower bound in (3) can be used with
[fixed-point amplitude amplification](https://arxiv.org/abs/1409.3305).
This is a mathematical circuit construction; no complete synthesized circuit or
formal quantum complexity theorem has been supplied in this repository.

[box_union.py](experiments/box_union.py) checks the accepted amplitudes exactly
on seven nonorthogonal degree-two examples of module ranks one and two, including
an action with 42-bit entries. It checks the character eigenvalue, the overlap
correction, and the energy distributions. Its
[retained results](experiments/box_union.json) concern the accepted branch, not
the unsimulated rejection amplitudes or full rotation circuits.

There is an exact limitation on the scalar circuit alone. If \(Q\) is an
energy-level projector and \(P_a\) are its commuting scalar projectors, then

\[
\sum_aP_aQP_a=Q.
\tag{5}
\]

This algebraic identity is checked as `commuting_observable_preserved` in
[ScalarSectors.lean](lean/ScalarSectors.lean). It preserves the unconditioned
energy distribution. Moreover, for every diagonal mixture supported on nonzero
integral points, each sector occurs with probability \(1/m\) and has the same
conditional energy distribution as the original mixture. Uniform coherent
superposition on a scalar-closed set, in contrast, lies entirely in the trivial
sector. Uniform position probabilities do not imply a maximally mixed density
operator.

For example, for \(\mathbb Z^n\), \(G=I\), and the ternary box,

\[
\Pr_{\Phi_a}[q(x)=1]=\frac{2n}{3^n-1}
\qquad\text{for every }a.
\tag{6}
\]

The degree-64 value is
\(1/26825654846035253786389446010\). This does not indicate hardness of
Euclidean SVP; coordinate units already solve it. It shows that this reference
state alone has no quasipolynomial shortest-vector overlap guarantee.

An explicit mixer can change energy probabilities. On \(\mathbb C[S]\), for
\(s_{ih}=J^he_i\), form the Neumann graph Laplacian

\[
K=\frac1{4Dm}\sum_{i,h}\sum_{x\in S:\ x+s_{ih}\in S}
(|x\rangle-|x+s_{ih}\rangle)
(\langle x|-\langle x+s_{ih}|).
\tag{7}
\]

Then \(0\le K\le I\), and \([K,U_J]=0\). Its degree is at most \(2Dm\),
and all neighbors and membership tests are explicitly computable. An individual
direction splits into two matchings using the parity of
\(\ell_{ih}(x)=(J^{-h}x)_i\), since
\(\ell_{ih}(s_{ih})=1\). These matchings supply reversible two-point blocks
for simulating the mixer. No arbitrary matrix-entry oracle is supplied.

Fix \(a=1\). The zero vector is absent from this character sector. Encode each
canonical representative injectively with \(b=\ell^{O(1)}\) bits. Independently
choose \(w_j\in\{1,\ldots,2b\}\) and write

\[
W=2b^2+1,\quad
z_w(x)=\sum_jw_j\operatorname{bit}_j(\operatorname{can}(x)),\qquad
V_{t,w}(x)=2\,\mathbf1_{q_G(x)>t}+z_w(x)/W.
\tag{8}
\]

Thus \(0\le V_{t,w}<3\). If a feasible orbit exists, a minimum of \(V_{t,w}\)
is feasible. With probability at least \(1/2\), its minimum feasible orbit is
unique: fixing all weights except \(w_j\), at most one value ties the best set
containing bit \(j\) with the best set omitting it; a union bound over \(b\)
coordinates gives failure probability at most \(b/(2b)\).

The concrete first path candidate is

\[
\boxed{\quad
H_{t,w}(s)=(1-s)(I-|\Phi_1\rangle\langle\Phi_1|)
 +sV_{t,w}+8s(1-s)K,\qquad0\le s\le1.
\quad}
\tag{9}
\]

Its initial ground state is explicitly preparable by (2)--(4). The rank-one
initial term can be simulated using that preparation and its inverse. All terms
preserve the chosen character sector; the relevant gap is **within that
sector**. Bounds on the operator norms and first two path derivatives are
constant. Measuring an endpoint ground state produces a feasible vector when
one exists. The original quadratic energy is checked on every measured output.

This would give exact SVP by binary search over
\(1\le t\le\min_iG_{ii}\), with repeated independent isolation weights, if the
path could be followed efficiently. This is a candidate algorithm with a
missing analytic bound, not a proved quasipolynomial algorithm.

For fixed rank bound \(r_0\), the desired unproved condition is: uniformly in
every input of rank \(r\le r_0\) and every nonempty threshold, a constant fraction
of weight choices have an isolated feasible minimum and satisfy

\[
\inf_{s\in[0,1]}
\operatorname{gap}_{a=1}H_{t,w}(s)
\ge2^{-C(\log_2(\ell+2))^c}.
\tag{10}
\]

Here \(C,c\) must be constants depending only on \(r_0\). A gap estimate of this
form, together with controlled simulation error, would put the bounded-operator
adiabatic runtime in the target range; the
[Jansen--Ruskai--Seiler estimates](https://arxiv.org/abs/quant-ph/0603175)
give explicit dependence on the gap. No proof of (10), or of an alternative
sufficient schedule bound, is available. In particular no current lemma uses
small module rank to control this gap.

[sector_path.py](experiments/sector_path.py) tests (9) on degree-four and
degree-eight rank-one examples with
\(G=I+B^{\mathsf T}B\), \(B=1+2X^{n/4}+X^{n/2}\).
Their exact global shortest vectors are first
verified by complete integer-ball enumeration using \(G\ge I\); every such
vector lies in the smaller box used in the experiment. The minimum energy is
five, while coordinate units have energy seven. This test family splits into
quartic blocks. The numerical threshold
is obtained from this offline ground truth, not from an oracle available to the
candidate algorithm. The
[retained floating-point diagnostics](experiments/sector_path.json) are:

| Degree | Sector dimension | Smallest observed gap, no mixer | With mixer strength 8 |
|---|---:|---:|---:|
| 4 | 10 | 0.415530 | 0.352921 |
| 8 | 410 | 0.065441 | 0.049911 |

Grid sampling and local refinement do not certify the minimum gap, even for
these inputs. These two observations give no asymptotic evidence for (10).
The selected mixer decreases the observed gap on both updated examples.
The [arithmetic descent and quartic solver](ARITHMETIC_ROUTE.md) solve this entire
benchmark family exactly before the quantum path is needed.
The [geometric isolation calculation](GEOMETRIC_ISOLATION.md) separately
proves an inverse-polynomial gap between displaced scalar objective
values. That does not establish the spectral gap along the Hamiltonian
path (9). The new construction instead reduces primitive recovery to
normalized Gaussian first-moment evaluation and leaves that evaluator's
complexity unproved.

The next mathematical task is to prove a structural gap estimate or find a
family falsifying this particular path, while keeping the full SVP target intact.
