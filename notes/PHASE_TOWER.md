The exact-SVP target remains unchanged. There is now a deterministic quantum
scalar-extension operation for cyclotomic coset samples. It doubles the
conductor, preserves the hidden secret through the exact lattice lift, and
uses **two input samples per output**, with no postselection. The initial
samples hiding an unknown shortest vector remain unconstructed.

The coset and phase-state viewpoint is developed by
[Boucher--Fouque--Shen](https://arxiv.org/html/2609.34996v1).
The degree-doubling operation below is derived directly from the twisted action
in [SCALAR_TOWERS.md](SCALAR_TOWERS.md). No novelty is claimed, and no
coset-problem solver is being treated as an SVP oracle.

Let \(A=(\mathbb Z/Q\mathbb Z)^D\), with \(J^n=-I\), where \(n\) is a power of two.
Put

\[
m=2n,\qquad g_J(b)=\sum_{i=0}^{b-1}J^i,\qquad g_J(m)=0,
\qquad \omega_Q=e^{2\pi i/Q},\qquad K=J^{\mathsf T}.
\]

Use the canonical nondegenerate dual pairing
\(B(y,x)=y^{\mathsf T}x\pmod Q\). In particular,
\(B(y,Jx)=B(Ky,x)\). A Gram matrix singular modulo \(Q\) is not substituted for
this pairing. The algebraic identities also hold for other additive pairings
with a specified dual action.

The input comprises independent, uniform known labels \(y\), each accompanied
by a phase state for one common unknown secret \(s\in A\):

\[
|\psi_y^{J,s}\rangle=
\frac1{\sqrt m}\sum_{b=0}^{m-1}
\omega_Q^{B(y,g_J(b)s)}|b\rangle.
\tag{1}
\]

These states arise from cyclotomic coset samples

\[
|\phi_x^{J,s}\rangle=
\frac1{\sqrt m}\sum_{b=0}^{m-1}|b\rangle|x+g_J(b)s\rangle
\tag{2}
\]

by Fourier transformation of the position register and measurement of its
frequency. Each label is uniform, independently of the offset \(x\), whose
phase is global. Definition (2) does not supply samples for an unknown optimum.

For the scalar extension, define

\[
T(x_0,x_1)=(Jx_1,x_0),\qquad S=(s,0).
\tag{3}
\]

The exact trajectory identities are

\[
\boxed{\begin{aligned}
g_T(2b)S&=(g_J(b)s,g_J(b)s),\\
g_T(2b+1)S&=(g_J(b+1)s,g_J(b)s).
\end{aligned}}
\tag{4}
\]

Take two input phase states, labelled \(y,z\), and reversibly compute
\(d=b_2-b_1\pmod m\). Write \(d=2a+c\), where \(0\le a<n\) and \(c\in\{0,1\}\).
Measure **only** \(a\). Keep \(c\) coherent and reindex the remaining registers by
\(j=2b_1+c\). Every measurement outcome contains exactly \(2m\) of the \(m^2\)
basis pairs and has probability \(1/n\). **Every outcome is used.**

For a fixed outcome \(a\), write \(b=b_1\) and update the known label to

\[
\boxed{\quad Y_a=(K^{2a}z,y).\quad}
\tag{5}
\]

The identity

\[
g_J((b+2a+c)\bmod m)s
=g_J(2a)s+J^{2a}g_J(b+c)s
\tag{6}
\]

and (4) give

\[
\begin{aligned}
&B(y,g_J(b)s)+B(z,g_J((b+2a+c)\bmod m)s)\\
&\qquad=B(z,g_J(2a)s)
 +\widetilde B\bigl(Y_a,g_T(2b+c)S\bigr),
\end{aligned}
\tag{7}
\]

where \(\widetilde B\) is the direct-sum dual pairing. The first term on the
right is independent of \(b,c\). The normalized conditional output is therefore

\[
\boxed{\quad
\omega_Q^{B(z,g_J(2a)s)}\,
\frac1{\sqrt{2m}}\sum_{j=0}^{2m-1}
\omega_Q^{\widetilde B(Y_a,g_T(j)S)}|j\rangle
\ \sim\ |\psi_{Y_a}^{T,S}\rangle.
\quad}
\tag{8}
\]

The factor preceding the sum is a global phase. It requires no knowledge of
\(s\) and no phase-correction oracle. The wraparound branch is included in (6).

The modular subtraction and register regrouping form an explicit permutation
of the entire input basis:

\[
(b_1,b_2)\longleftrightarrow
\left(a,\ j=2b_1+c\right),\qquad
b_1=\lfloor j/2\rfloor,\quad
b_2=b_1+2a+(j\bmod2)\pmod m.
\tag{9}
\]

There are no rejected branches. Measuring \(c\) would destroy the even/odd
coherence in (8), so it is retained as part of the output register.

Since \(J^m=I\), also \(K^m=I\). Consequently (5) is a bijection on the two
input labels for each measured \(a\), with inverse
\((u,v)\mapsto(v,K^{-2a}u)\). Measurement probabilities are independent of both
labels and the secret. Conditional output labels are thus uniform, and calls
on disjoint input copies give independent output samples for the same \(S\).

Encode the uniform label \(Y_a\) in a position register, apply the inverse
Fourier transformation, and discard its classical copy. Character orthogonality
shows that the resulting density operator is the uniform-offset mixture of
the lifted coset states (2). Thus (8) also implements a conversion of coset
samples, with \((J,s,m,A)\mapsto(T,S,2m,A\oplus A)\).

The exact input-copy recurrence is

\[
\boxed{\quad D_0=1,\qquad D_{k+1}=2D_k,\qquad D_k=2^k.\quad}
\tag{10}
\]

For a final degree polynomial in the original input length, this is polynomial,
and the reversible arithmetic overhead is polynomial as well. Register
regrouping uses modular subtraction and bit operations. The dual-label update
uses known matrix powers modulo \(Q\). The fusion operation itself requires
no synthesized phase rotations. Approximation in the initial samples and in
Fourier transformations must still be accounted for.

The coefficient modulus \(Q\) stays fixed throughout this construction.
Any downstream solver's dependence on \(\log Q\) still needs its own bound.

For the primitive promised task, the
[small-modulus recovery theorem](SMALL_MODULUS_RECOVERY.md) supplies that
bound: a power of two \(Q=O(\sqrt{rn})\) suffices, independently of
coefficient height. Measuring adjacent pairs in (1) gives ordinary
vector-dihedral samples for \(s\bmod QL\). The corresponding ordinary
orbit family with phase \(B(y,J^bs)\) gives samples for
\((1-J)s\bmod QL\), which also suffice by metric recovery. A common
short-residue sample source is still required.

Because the complete operation is a quantum channel with no conditioning on
success, the trace-distance error after fusing \(2^k\) independent inputs of
error at most \(\varepsilon\) is at most \(2^k\varepsilon\), plus gate error.
There is no inverse-postselection-probability amplification. The quantum
channel and trace-norm statements are mathematical, not formal Lean semantics.

For the lattice metric, retain

\[
\widetilde G=\operatorname{diag}(G,G),\qquad
T^{2n}=-I,\qquad T^{\mathsf T}\widetilde GT=\widetilde G,
\qquad \lambda_1(\widetilde L)=\lambda_1(L).
\tag{11}
\]

This conversion is compatible with the exact SVP-preserving scalar extension,
including arbitrary invariant metrics and nonfree modules. A shortest hidden
\(s\) maps to a shortest hidden \((s,0)\) at the same ring rank. No global-unit
restriction is used.

[PhaseTower.lean](../formalization/PhaseTower.lean) checks the trajectories, full-turn and
wraparound identities, and the zero-offset phase identities.
[CoherentPhaseTower.lean](../formalization/CoherentPhaseTower.lean) proves the offset
identities and their global-phase amplitude form, the dual-label equivalence,
the complete regrouping permutation, every outcome's cardinality, the concrete
cyclic parity split, and (10). Its statement does not formalize Hilbert spaces,
Fourier gates, quantum channels, or an operational gate-count semantics.
[PhaseTowerProblem.lean](../formalization/PhaseTowerProblem.lean) instantiates the dual
action, label equivalence, both phase identities, cyclotomic relation, and
shortest-vector transport for every original `IntegralCyclotomicLattice` input.

The earlier zero-offset-only postselection construction is retained as a
baseline in `PhaseTower.lean`; its quasipolynomial recurrence is not the cost
of the deterministic operation (8).

[phase_tower.py](../code/experiments/phase_tower.py) checks 24 cases through degree 32,
ring ranks one and two, and phase moduli 4 and 8. It includes nonorthogonal
bases and invariant metrics with cross terms. All 109,200 all-outcome phase
checks pass exactly. Three small cases independently compare every output
coset density-matrix entry for every coarse measurement outcome: all 37,120
entries agree with the target, including even/odd coherences. Complete basis
permutations and their inverses are checked. The
[retained data](../code/experiments/phase_tower.json) also records the baseline tests.

The missing step for the full target remains substantive: (1) must be produced
for the input action \(J\) and an unknown optimum, or replaced by an equivalent
metric-dependent primitive-coset algorithm. This conversion contains no
operation that favors short secrets over long ones.

Starting from binary DCP on the underlying integer module instead produces an
induced larger module after the lifts. It does not identify its scalar action
with the original specified \(J\)-action. Its integer rank cannot be silently
substituted for the input ring rank. The universal quasipolynomial quantum
exact-SVP theorem remains unproved here.

The [Gibbs factory analysis](GIBBS_FACTORY.md) constructs a metric-dependent
rejection kernel with certified energy shifts and counts its acceptance cost.
It also checks the common-secret premise: fresh independent Gibbs draws have
different fusion outputs from copies sharing one secret. For coherent
superpositions of secrets, the phase preceding (8) must be retained.
