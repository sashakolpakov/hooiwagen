The universal quasipolynomial quantum exact-SVP goal remains unproved. This
construction supplies a metric-dependent rejection kernel with certified
energy shifts. Its acceptance bound is proved for a concrete nonunit benchmark,
not uniformly for the full target class.

Let \(q(x)=x^{\mathsf T}Gx\), and suppose certified bounds give

\[
x\ne0\Longrightarrow L\le q(x),\qquad
\|x\|^2\le c q(x),\qquad c,L\in\mathbb Z_{>0}.
\tag{1}
\]

Choose \(0<s<1\), \(0<\tau\le s^c\). Propose the product discrete Gaussian
proportional to \(s^{\|x\|^2}\), conditioned on \(x\ne0\), and accept with probability

\[
\boxed{A(x)=\left(\frac{\tau}{s^c}\right)^{q(x)-L}
s^{c q(x)-\|x\|^2}.}
\tag{2}
\]

Both exponents are nonnegative, so \(A(x)\in[0,1]\), and

\[
\boxed{s^{\|x\|^2}A(x)=s^{cL}\tau^{q(x)-L}.}
\tag{3}
\]

Accepted points have exactly the nonzero Gibbs law \(\Pr[x]\propto\tau^{q(x)}\).
Coherently, compute the energy and exponents, rotate an acceptance qubit with
amplitude \(\sqrt{A(x)}\), and uncompute the arithmetic. Amplitude amplification
may use the proposal preparation and its inverse. All preparation, arithmetic,
approximation, and amplification costs must be counted.

Write

\[
\theta(s)=\sum_{z\in\mathbb Z}s^{z^2},\quad
Z_\tau=\sum_x\tau^{q(x)},\quad
\lambda=\min_{x\ne0}q(x),\quad M=\#\{x:q(x)=\lambda\}.
\]

The exact acceptance and shortest-vector success probabilities per proposal are

\[
p_{\rm acc}=\frac{s^{cL}\tau^{-L}(Z_\tau-1)}{\theta(s)^D-1},\qquad
\boxed{p_{\rm shortest}=\frac{M s^{cL}\tau^{\lambda-L}}{\theta(s)^D-1}.}
\tag{4}
\]

If \(L=\lambda\), shortest success is independent of the low-temperature
parameter. No shortest vector is supplied to the rejection kernel. The uniform
existence proof still needs efficient certificates and a quasipolynomial lower
bound for (4); no current theorem derives that bound from fixed ring rank.

For the [norm-97 metric](DYADIC_COUNTEREXAMPLE.md), Lean checks

\[
q(x)\ge10\quad(x\ne0),\qquad \|x\|^2\le2q(x).
\tag{5}
\]

Set \(s=2/3\), \(\tau=2^{-8}\), \(c=2\), \(L=10\). The actual acceptance rule is

\[
A(x)=\left(\frac{2^{-8}}{(2/3)^2}\right)^{q(x)-10}
(2/3)^{2q(x)-\|x\|^2}.
\tag{6}
\]

The exact retained intervals prove

\[
p_{\rm shortest}>1.4817\cdot10^{-9},\qquad
\Pr[q(x)=10\mid\text{accepted}]>0.99987.
\tag{7}
\]

At \(\tau=2^{-16}\), shortest success is unchanged and conditional accuracy
exceeds \(0.9999999989\). This is an explicit sampler for a certified input.
The benchmark has 64 shortest vectors by independent exact enumeration; the
formal rejection identity uses only (5).

For comparison, the unshifted proposal \(\tau^{\|x\|^2/2}\) accepts with weight
\(\tau^{q(x)-\|x\|^2/2}\). At \(\tau=2^{-8}\), its target-preparation acceptance
exceeds 0.15, but preparation followed by zero rejection succeeds with
probability about \(8.04\cdot10^{-24}\). Conditioning that proposal on nonzero
raises the probability only to about \(9.48\cdot10^{-24}\). Formula (2) removes
this temperature penalty using the already checked lower bound.

Ordinary product Gibbs sampling under the scalar lift has a separate exact
limitation. If \(W=M\tau^\lambda\) and \(Z=Z_\tau>1\), then

\[
Z_{L^{\oplus d}}=Z^d,\qquad
\Pr[\text{shortest}\mid x\ne0,L^{\oplus d}]
=\frac{dW}{Z^d-1}\le\frac{W}{Z-1},
\tag{8}
\]

\[
\frac{2W}{Z^2-1}=\frac{2}{Z+1}\frac{W}{Z-1}
<\frac{W}{Z-1}\quad(W>0).
\tag{9}
\]

A shortest nonzero product vector has exactly one nonzero shortest component.
Bernoulli's inequality \(Z^d-1\ge d(Z-1)\) proves (8). These statements concern
this sampler, not the existence of other quantum optimization algorithms.

The common-secret premise of [PHASE_TOWER.md](PHASE_TOWER.md) must be preserved:

\[
\left(\sum_s\mu_s\rho_s\right)^{\otimes2}
\ne\sum_s\mu_s\rho_s^{\otimes2}
\quad\text{in general}.
\tag{10}
\]

For the actual first fusion permutation, phase modulus four, labels \(y=z=1\),
and the symmetric Gibbs law on \(\{-1,0,1\}\) at \(\tau=1/2\), the output entry
\((1,3)\) is \(1/16\) for independent secrets and \(1/4\) for a shared secret.
If a vector is first sampled classically, copies for that same known vector can
be prepared, but fusion leaves its sampling law unchanged. For a coherent
superposition of secrets, the secret-dependent phase in the fusion formula must
be retained; it is not one global phase across that superposition.

[GibbsLift.lean](../formalization/GibbsLift.lean) checks product partition and minimum weights,
the valid shifted rejection probabilities and identity (3), the unshifted cost
cancellation, and (8)--(9), over arbitrary ordered fields.
[GibbsSpectral.lean](../formalization/GibbsSpectral.lean) proves the spectral bound in (5)
by an exact integer square identity and instantiates shifted rejection for
every nonzero vector of the original norm-97 lattice.
[ReplicaConsistency.lean](../formalization/ReplicaConsistency.lean) checks the distinct
density entries in (10).

[gibbs_lift.py](../code/experiments/gibbs_lift.py) enumerates all 72,609 integer points
of energy at most 24 using rational pruning. Its
[retained interval bounds](../code/experiments/gibbs_lift.json) include the omitted
infinite tail. The exact estimate is

\[
\sum_{q(x)>R}\tau^{q(x)}
\le\tau^{(R+1)/2}
\left(1+\frac{2\tau^{1/4}}{1-\tau^{1/4}}\right)^{16}.
\tag{11}
\]

The one-dimensional proposal tail satisfies
\(\sum_{j>K}s^{j^2}\le s^{(K+1)^2}/(1-s)\).
All probability comparisons and interval endpoints are exact rationals;
decimals are displays. The infinite summability and tail estimates, coherent
sampler interpretation and gate costs are mathematical arguments outside the
Lean statements.

The same certified metric admits a completely finite sampler. Put

\[
\mathcal B=\{-4,\ldots,4\}^{16},\quad s=2/3,\quad \tau=2^{-40},\quad
\theta_4(s)=\sum_{j=-4}^4s^{j^2}.
\tag{12}
\]

Every shortest vector lies in \(\mathcal B\): (5) gives
\(x_i^2\le\|x\|^2\le20\), hence \(|x_i|\le4\).
Prepare sixteen independent nine-point states

\[
\bigotimes_{i=1}^{16}\left(
\theta_4(s)^{-1/2}\sum_{j=-4}^4s^{j^2/2}|j+4\rangle
\right).
\tag{13}
\]

This proposal **includes zero**. Set its acceptance bit to zero at the zero
vector; elsewhere use (2), with \(c=2,L=10\). No conditional nonzero Gaussian
preparer is assumed. A single shortest witness proves

\[
p_{\rm acc}\ge p_0:=\frac{s^{20}}{\theta_4(s)^{16}}
>2.3163\cdot10^{-11}.
\tag{14}
\]

The witness certifies this bound and is not used to prepare the state. No
shortest-vector count or histogram enters (12)--(14). Since all nonminimal
nonzero energies are at least 12, a finite counting bound gives

\[
\Pr[q(x)=10\mid\mathrm{accepted}]
\ge\frac1{1+9^{16}\tau^2}
>0.9999999984.
\tag{15}
\]

For completeness an explicit bounded amplification schedule is available.
Let \(M=2^{18}\); exact rational arithmetic gives \(M^2p_0\ge1\).
In each of 80 independent rounds, choose with equal probability between a
plain preparation attempt and a Grover iterate whose iteration count is
uniform in \(\{0,\ldots,M-1\}\). The latter choice uses 18 random bits.
For \(p\le1/2\), writing \(\sin^2\vartheta=p\), the usual rotation identity is

\[
\frac1M\sum_{j=0}^{M-1}\sin^2((2j+1)\vartheta)
=\frac12-\frac{\sin(4M\vartheta)}{4M\sin(2\vartheta)}
\ge\frac14.
\tag{16}
\]

Here \(\sin(2\vartheta)\ge\sqrt{2p_0}\), so the displayed bound follows from
\(M^2p_0\ge1\). If \(p\ge1/2\), the plain branch succeeds with probability at
least \(1/2\). Thus each mixed round succeeds with probability at least \(1/8\).
This is an application of the standard
[randomized quantum search analysis](https://arxiv.org/abs/quant-ph/9605034).
Every successful branch has the same normalized accepted state, so randomizing
the iteration count does not change (15).

There are at most \(80(2M+1)=41\,943\,120\) calls to the explicit preparer
and its inverse, with failure at most \((7/8)^{80}<1/40000\).
If each call has operator-norm error at most \(2^{-80}\), twice the sum of
these errors bounds the measurement total-variation error. Combining it with
(15) still gives shortest-vector success greater than \(0.9999\).
The energy is at most 17,920 on the box, by
\(q(x)\le16\sum_{ij}|G_{ij}|\), so 15 bits suffice for its unsigned register.
The coordinate preparation, acceptance rotation and their inverses are finite
circuits with polynomial precision cost; the displayed call bound is not a
gate-count bound for those circuits. Their operational semantics have not
been formalized here.

[RotationAmplification.lean](../formalization/RotationAmplification.lean) proves the
unknown-probability amplification bound algebraically, without trigonometry.
For weighted amplitudes initialized at \((a_0,b_0)=(1,1)\), put

\[
\binom{a_{j+1}}{b_{j+1}}=
\begin{pmatrix}1-2p&2(1-p)\\-2p&1-2p\end{pmatrix}
\binom{a_j}{b_j},\qquad pa_j^2+(1-p)b_j^2=1,
\]

\[
F_p(a,b)=-\frac{pa^2}{2}-\frac{(1-2p)ab}{4}.
\]

The checked identities are

\[
F_p(a_M,b_M)+\frac14=\sum_{j<M}pa_j^2-\frac M2,\qquad
64p(1-p)\left(F_p(a_M,b_M)+\frac14\right)^2\le1.
\]

They imply the mixed-round success bound \(1/8\) whenever \(p\ge p_0>0\),
\(p\le1\), and \(M^2p_0\ge1\). `sampler_round_lower` instantiates this theorem
with the actual finite acceptance mass, rather than assuming that mass is known.
The Hilbert-space interpretation of these weighted coordinates remains outside
the formal statements.

[GibbsFinite.lean](../formalization/GibbsFinite.lean) checks the general finite concentration
theorem, coverage of every shortest vector by the box, the product proposal
normalization, valid acceptance probabilities, the exact conditional Gibbs
identity, the witness acceptance lower bound and all numerical budgets above.
[finite_gibbs.py](../code/experiments/finite_gibbs.py) reproduces the
[rational bounds](../code/experiments/finite_gibbs.json) without enumerating the box
or using the retained energy histogram.

[replica_consistency.py](../code/experiments/replica_consistency.py) applies the actual
fusion permutation to full density matrices over \(\mathbb Q(i)\). All 768
checked entries across three Gibbs parameters and all Fourier-label pairs
agree with the formulas. Its [data](../code/experiments/replica_consistency.json) also
checks that shared-secret outputs match the intended lifted coset family.

The next structural task is to construct efficiently sampled reference energies
and certified lower bounds for which (4) is uniformly quasipolynomial in the
full target class. The current construction supplies the rejection kernel and
exact accounting, not that structural theorem.

The [sequential cooling calculation](COOLING_ROUTE.md) now checks the
normalization of gradual diagonal filters. Even with the exact minimum
granted as the energy shift, the joint accepted shortest mass equals its
initial mass. A standard rank-one family has polynomially many stages,
each with acceptance above one half, but exponentially small total
accepted shortest probability. The same inputs admit a fresh product
sampler with constant shortest probability. Thus the calculation
isolates the cost of this filtering implementation; it does not exclude
a distribution-changing quantum sampler or the existence target.
