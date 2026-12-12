The primitive promise makes a polynomial coefficient modulus sufficient
for recovering an unknown short vector, even in an arbitrarily ill-conditioned
integer basis. Recovery uses the published determinant-scale decoder. It
does not construct the metric-dependent phase samples needed before recovery.

The later [geometric isolation reduction](GEOMETRIC_ISOLATION.md) supplies
another sufficient route: evaluate a normalized Gaussian first moment at
a known small random displacement, then use the same published unique
decoder to recover the isolated minimum. It does not require a shared
hidden-residue batch. Its efficient normalized-moment evaluator is still
unconstructed; the phase-sample requirements below remain an independent
sufficient route.

Let \(n=2^k\ge2\), \(D=rn\), \(R=\mathbb Z[\zeta_{2n}]\), and let
\((L,q,J)\) be any original integral invariant input, including nonfree
modules. Write
\[
\Pi=I-J,\qquad S=I+J+\cdots+J^{n-1},\qquad \Pi S=S\Pi=2I.
\]
Assume the primitive-decoder promise
\[
\mu=\lambda_1(\Pi L)^2>B\ge1.
\tag{1}
\]
The argument in [PRIMITIVE_COSET.md](PRIMITIVE_COSET.md) gives
\[
\lambda_1(L)^2>B/2.\tag{2}
\]
One explicit proof uses the orthogonal quarter turn \(I=J^{n/2}\).
Since \(I^2=-1\) and \(I\) is an isometry, \(b(v,Iv)=0\), and hence
\[
q((1-I)v)=2q(v),\qquad
(1-I)v=(1-J)(1+J+\cdots+J^{n/2-1})v\in\Pi L.
\]
For \(v\ne0\) this image is nonzero. Applying (1) gives
\(B<2q(v)\), which proves (2).
Choose the smallest power of two \(Q\) with \(Q^2\ge64D\). Thus
\[
8\sqrt D\le Q<16\sqrt D,\qquad \log Q=O(\log D).
\tag{3}
\]
The case \(n=1\) has integer dimension at most the fixed rank bound
and can be handled separately by fixed-dimension exact CVP.

**Recovering from a residue.** Suppose the supplied data are only
\[
\nu=\Pi v\pmod{QL},\qquad q(v)\le B,
\tag{4}
\]
for an unknown \(v\in L\). Define
\[
K_Q=\{x\in L:\Pi x\in QL\}
    =\frac{Q}{\pi}L
    =\frac Q2 SL,
\qquad T=\frac Q2 S.
\tag{5}
\]
These are equalities of modules inside the rational space. In particular
\[
QL\subseteq K_Q\subseteq(Q/2)L.
\tag{6}
\]
Both \(T\) and its scalar action are explicit integer matrices; \(T\)
is injective and commutes with \(J\). A basis presentation of \(K_Q\)
has Gram matrix \(T^{\mathsf T}GT\) and action \(J\), so its ring rank
is still \(r\). All entries and rational target coordinates below have
polynomial bit length in the input, although their numerical magnitudes
need not be polynomial. No small-coordinate representative is assumed.

Take any integer coordinate representative of \(\nu\). Since \(QL\subseteq
\Pi L\), consistency of (4) is exactly
\[
a=\Pi^{-1}\nu=S\nu/2\in L.
\tag{7}
\]
If (7) fails, reject. Otherwise the solutions of (4) form the single
coset \(a+K_Q\).

For every Euclidean lattice \(M\) of dimension at most \(D\),
\[
\operatorname{nd}_{\min}(M)\ge\frac{\lambda_1(M)}{\sqrt D}.
\tag{8}
\]
Indeed each nonzero sublattice \(W\subseteq M\) satisfies
\(\lambda_1(M)\le\lambda_1(W)\le\sqrt{\operatorname{rank}W}\,
\operatorname{nd}(W)\). This is also the inequality in the locally
audited Corollary 11.4(c) of the released paper.

Equations (2), (3), (6) and (8) imply
\[
\lambda_1(K_Q)^2>\frac{Q^2B}{8},\qquad
\operatorname{nd}_{\min}(K_Q)^2>
       \frac{Q^2B}{8D}\ge8B>4B.
\tag{9}
\]
Hence the released unique decoder, Corollary 11.15, applies with radius
\(\sqrt B\). It returns the list of points \(w\in K_Q\) with
\(q(a-w)\le B\). The list has at most one point, and on (4) contains
\(w=a-v\). Return \(v=a-w\).

Corollary 11.15 uses one canonical-filtration query of degree \(n\),
ring rank \(r+1\), and polynomial bit length, plus polynomial work.
The published filtration algorithm therefore gives a uniform
quasipolynomial quantum recovery algorithm for fixed \(r\). Its input
is \((G,J,B,\nu)\); it does not receive \(v\), a short-vector witness,
or a change to a favorable basis. The final congruence, primitive
residue and energy are checked exactly. The same decoder is defined
outside the promise; only promised inputs need its success guarantee.

The precise source is
[Corollary_11_15](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDetails/P01/PartTwo.lean#L220),
with its proof in `QL.P01.corollary_11_15`. This theorem and
`QL.P01.corollary_11_4c` belong to the completed
[248-theorem local Lean audit](../references/published_audit.json).
The public source is pinned at
[487d5598](https://github.com/anthropics/formal-math/tree/487d55985d80f85f6b749248c513ec43eae38336/lattices).

**From scalar-orbit phase samples to (4).** There is a lossless reduction
to ordinary vector dihedral phase samples. Let
\(\omega=e^{2\pi i/Q}\), \(K=J^{\mathsf T}\), and suppose that, for one
common unknown \(v\), a batch provides independent uniform labels
\(y\in(\mathbb Z/Q)^D\) with
\[
|\Omega_y^{J,v}\rangle=
\frac1{\sqrt{2n}}\sum_{b=0}^{2n-1}
       \omega^{\langle y,J^bv\rangle}|b\rangle.
\tag{10}
\]
Measure only \(a=\lfloor b/2\rfloor\), retaining \(c=b\bmod2\)
coherently. Every outcome \(0\le a<n\) has probability \(1/n\).
The resulting qubit, up to its conditional global phase, is
\[
\frac1{\sqrt2}
  \left(|0\rangle+
    \omega^{\langle-K^{2a}y,\,\Pi v\rangle}|1\rangle\right).
\tag{11}
The updated label \(-K^{2a}y\) is uniform and known, because \(J\)
is invertible modulo \(Q\). Thus no outcome is discarded and each
orbital sample gives one vector-DCP phase sample for \(\nu=\Pi v\bmod QL\).

For comparison, the geometric samples in [PHASE_TOWER.md](PHASE_TOWER.md),
with phase \(\langle y,g_J(b)v\rangle\), give the same qubit construction
with label \(K^{2a}y\) and secret \(v\bmod QL\), since
\(g_J(2a+1)-g_J(2a)=J^{2a}\). They can be decoded on \(QL\) directly.
The construction (10)--(11) shows that the more natural ordinary
scalar-orbit phase family is sufficient as well.

Orbital states (10) depend, as density matrices, only on \(\Pi v\bmod QL\):
changing \(v\) by an element of \(K_Q\) adds a phase constant in \(b\).
Consequently the batch need only share this finite residue, not a
particular large integer lift. Uniform independent labels are required
conditional on that common residue. A coherent superposition of different
residues must not be silently replaced by a classical mixture.

For power-of-two \(Q\), the
[vector-DCP algorithm](https://arxiv.org/html/2611.18857v1#S4.SS5)
uses \((D+1)^{O(\log Q)}\) clean samples and time, up to polynomial
precision factors. By (3) this is \(2^{O(\log^2(D+2))}\). The algorithm
operates on the known-label qubit form (11). Its sampling cost must be
supplied by the factory; the theorem does not produce lattice samples.

It follows that a sufficient remaining quantum primitive is a uniform
quasipolynomial factory for a batch of (10), or an equivalent batch of
(11), whose common unknown residue decodes to a vector in the prescribed
primitive coset with energy at most \(B\) with inverse-quasipolynomial
probability. More precisely, let \(\rho_\nu\) denote one sample, including
its classical uniform label, and let \(\Gamma_{B,\delta}\) be the classes
whose short lift lies in \(\delta+\pi L\) and has energy at most \(B\).
For some known inverse-quasipolynomial lower bound \(p\), it is enough
to prepare a state \(\widetilde\rho\) satisfying
\[
\rho_\mu^{(S)}=\sum_\nu\mu_\nu\rho_\nu^{\otimes S},\qquad
\mu(\Gamma_{B,\delta})\ge p,\qquad
\tfrac12\|\widetilde\rho-\rho_\mu^{(S)}\|_1\le p/20.
\tag{11a}
\]
Here \(S\) is a quasipolynomial sample bound for a cutoff version of
the phase decoder. Choose cutoffs and the metric-decoder error so that
their conditional joint success probability is at least \(2/3\).
Contractivity of trace distance then gives a checked short output with
probability at least \((2/3)p-p/20>p/2\). Repetition \(O(1/p)\) times
gives constant success probability, with quasipolynomial total cost.
For independent copies conditional on \(\nu\), error \(O(p/S)\) per
copy suffices for (11a). Alternatively, a uniform conditional error
\(O(1/S)\) for every \(\nu\) preserves a constant conditional decoding
probability and also suffices. An unconditional constant trace error
would not suffice when \(p\) is small. These are sampling requirements,
not properties yet established for an input-only factory.

**Where the search still occurs.** The finite quotient in this recovery is
large:
\[
[L:K_Q]=Q^D/2^r,\qquad[K_Q:QL]=2^r.
\tag{12}
\]
Therefore a small numerical modulus does not give a small search space.
For standard rank-one \(L=R\), \(B=1\), exactly \(2n\) residue classes
contain a bounded point, among \(Q^n/2\) possible values of \(\nu\).
Uniformly guessing an admissible \(\nu\) succeeds with probability
\(4n/Q^n\). This limits uniform guessing in this construction, not SVP
on the standard lattice. The metric-dependent factory or relative
determinant search remains unconstructed. The result here removes the
large-coordinate modulus obstacle from that factory's specification;
it is not a proof of the full exact-SVP algorithm.

**Checks.** [SmallModulusRecovery.lean](../formalization/SmallModulusRecovery.lean)
proves the integral kernel parametrization (5), its coset version,
the numerical determinant-radius bound in (9), uniqueness of a short
lift from the parallelogram law, and both adjacent-pair phase identities.
The numerical bound explicitly assumes the minimum-length and
Minkowski inequalities; the use of the released decoder is the
mathematical composition above, not a formal quantum circuit.
The [local axiom audit](../formalization/small_modulus_audit.json) reports the
axioms of these sixteen named lemmas, including the quarter-turn
identity and the lower bound (2) instantiated for the full original
\((G,J)\) input model. Replay with `python3 lean/audit.py`.

[small_modulus_recovery.py](../code/experiments/small_modulus_recovery.py)
checks 13 recovery instances and 984 exact phase-exponent identities,
including nonfree rank-one and rank-two inputs and basis changes with
160-bit shear coefficients. The comparator is exact rational-LDL CVP
enumeration, which can take exponential time; the experiment does not
execute the published quantum decoder. Its
[report](../code/experiments/small_modulus_recovery.json) distinguishes the
checked identities from the missing phase factory.
