The primitive problem has a uniform reduction to a normalized first
moment of a Gaussian at a known, slightly displaced target. A random
displacement isolates one original minimum with constant probability
and an inverse-polynomial energy gap. This does not yet give an efficient
moment algorithm: its normalization is the remaining analytic task.

The [uniform-ball alternative](UNIFORM_BALL_ISOLATION.md) now replaces
Gaussian integration in the isolation step by a fully checked Haar-volume
argument with success probability at least three quarters before rounding.
It uses the same temperature and recovery accuracy. The direct centered
rejection envelope remains unsuitable, as quantified in
[MOMENT_NORMALIZATION.md](MOMENT_NORMALIZATION.md).

Let \(V\) be the Euclidean space of the input lattice, \(n\ge2\), \(D=rn\),
\(K=(1-J)L\), and \(C=\delta+K\ne K\). Assume

\[
\lambda_1(K)^2>B\ge1,\qquad
m=\min_{v\in C}\|v\|^2\le B.
\tag{1}
\]

All statements below allow nonfree modules, arbitrary integral bases,
and arbitrary invariant integral metrics. Since reduction modulo two of
an integral quadratic form is additive and \(J\)-invariant,

\[
q(C)\subseteq q(\delta)+2\mathbb Z.
\tag{2}
\]

Thus every nonminimum has energy at least \(m+2\). Also
\(B/2<m\le B\), by the quarter-turn argument already proved in
[SMALL_MODULUS_RECOVERY.md](SMALL_MODULUS_RECOVERY.md).

**Geometric isolation.** The finite set
\(S=\{v\in C:q(v)=m\}\) lies on the sphere of radius \(R=\sqrt m\).
Distinct points satisfy \(\|v-w\|>\sqrt B\ge R\). Put
\(F(g)=\max_{v\in S}\langle g,v\rangle\), and partition \(V\),
up to null boundaries, into the polyhedral cones where a specified
\(v\) maximizes this functional. Ties have Gaussian measure zero.

For \(g\) in the cone of \(v\), translate it to
\(g'=g+\varepsilon v/R\). Since the points have equal norms,

\[
\langle g',v-w\rangle
\ge\frac{\varepsilon}{2R}\|v-w\|^2
>\frac{\varepsilon B}{2R}
\ge\frac{\varepsilon\sqrt B}{2}
\quad(w\ne v).
\tag{3}
\]

The translated cones are disjoint: their points have different unique
maximizers. If \(\varphi\) is the standard Gaussian density, their
total Gaussian mass is

\[
\begin{aligned}
\sum_v\int_{A_v}\varphi(g+\varepsilon v/R)\,dg
&=e^{-\varepsilon^2/2}
  \mathbb E e^{-\varepsilon F(g)/R}\\
&\ge e^{-\varepsilon^2/2-\varepsilon\mathbb EF(g)/R}
 \ge e^{-\varepsilon^2/2-\varepsilon\sqrt D}.
\end{aligned}
\tag{4}
\]

The first inequality is Jensen; the second uses
\(F(g)\le R\|g\|\) and \(\mathbb E\|g\|\le\sqrt D\).
Choose \(\varepsilon=1/(4\sqrt D)\). Markov gives
\(\Pr[\|g\|>4\sqrt D]\le1/16\), so a fresh standard Gaussian
has, with probability at least

\[
e^{-9/32}-1/16>2/3,
\tag{5}
\]

both norm at most \(4\sqrt D\) and a unique maximizer with linear
margin at least \(\sqrt B/(8\sqrt D)\).
The translations are only a measure argument; sampling a fresh Gaussian
does not require knowing a winning point.

Round the Gaussian in the physical metric to error at most
\(1/(256\sqrt D)\). The resulting rational \(\widehat g\) has
norm at most \(5\sqrt D\), and its maximizing point still has margin
at least \(\sqrt B/(16\sqrt D)\). Gaussian generation and the
rounding can be implemented with a coupling failure below \(1/100\),
so these properties hold with probability at least \(1/2\).
In an arbitrary input basis, use an exact rational LDL factorization
\(G=A\operatorname{diag}(d_i)A^{\mathsf T}\). Generate approximate
independent standard normals \(z_i\), approximate
\(u_i=z_i/\sqrt{d_i}\) to the required relative precision, and solve
\(A^{\mathsf T}\widehat g=u\) exactly over the rationals. The identity
\(q(\widehat g)=\sum_i d_i u_i^2\) makes the physical coupling error
depend on the one-dimensional approximations rather than the condition
of the coordinate basis. All required bit lengths are polynomial in
the input length and \(\log D\).
This is a coupling to a rounded Gaussian, not a total-variation claim
between a discrete and a continuous distribution.

Let \(b=\lceil\sqrt B\rceil\), \(d=\lceil\sqrt D\rceil\), and
choose the explicit rational displacement

\[
t=\frac{\widehat g}{128bd}.
\tag{6}
\]

It satisfies \(\|t\|\le1/(16\sqrt B)\). On the good event, the
minimum of \(q_t(v)=\|v-t\|^2\) on \(S\) is unique, say \(v_*\),
and every other point of \(S\) has energy at least

\[
q_t(v_*)+\gamma,
\qquad \gamma=\frac1{4096D}.
\tag{7}
\]

Indeed (6)'s denominator is at most \(512\sqrt{BD}\), and the
energy difference is twice the linear margin divided by that denominator.
The perturbation does not promote an original nonminimum. For
\(E=q(w)\ge m+2\),

\[
q_t(w)-q_t(v)
\ge E-m-2\|t\|(\sqrt E+\sqrt m)
\ge\frac{E-m}{2}\ge1\qquad(v\in S).
\tag{8}
\]

For the middle inequality use
\((\sqrt E+\sqrt m)/(E-m)\le\sqrt{B+2}\le2\sqrt B\).
Therefore \(v_*\) is the unique closest point of the displaced coset
problem, is an original shortest coset point, and has gap at least (7).
The rank-one root orbit and multiple minimizing orbits require no
uniqueness assumption before this displacement.

**A uniform temperature and first-moment bound.** Set

\[
\beta=2^{16}D^2,\qquad
Z(t)=\sum_{v\in C}e^{-\beta\|v-t\|^2},\qquad
M(t)=\frac{\sum_{v\in C}v e^{-\beta\|v-t\|^2}}{Z(t)}.
\tag{9}
\]

Packing disjoint radius-\(\sqrt B/2\) balls around points of \(C\)
shows that \(C\cap B(0,a\sqrt B)\) has at most \((1+2a)^D\)
points. Thus the nonwinning points of norm at most \(2\sqrt B\)
contribute relative mass at most

\[
5^D e^{-\beta\gamma}\le e^{-14D}.
\tag{10}
\]

For \(q(w)>4B\), the same Cauchy--Schwarz estimate gives
\(q_t(w)-q_t(v_*)\ge q(w)/2\). In the annulus
\(jB<q(w)\le(j+1)B\), \(j\ge4\), there are at most
\(2^{D(j+1)}\) points and
\(\|w-v_*\|\le2^j\sqrt B\). Using \(\beta\ge16D\),

\[
\begin{aligned}
\sum_{q(w)>4B}e^{-\beta(q_t(w)-q_t(v_*))}
 &\le2e^{-24D},\\
\sum_{q(w)>4B}\|w-v_*\|e^{-\beta(q_t(w)-q_t(v_*))}
 &\le2\sqrt B e^{-20D}.
\end{aligned}
\tag{11}
\]

The annuli partition the far points, including boundary points in the
preceding annulus. Combining (10)--(11), and using the winner's unit
relative weight in the denominator, proves

\[
\Pr_{D_{C,\beta,t}}[v=v_*]>0.99,\qquad
\boxed{\|M(t)-v_*\|\le5\sqrt B e^{-14D}
                         <\frac{\sqrt B}{256\sqrt D}.}
\tag{12}
\]

**The algorithmic reduction.** A normalized-first-moment oracle that
returns a rational \(\widehat M\) with
\(\|\widehat M-M(t)\|\le\sqrt B/(256\sqrt D)\) is sufficient.
Then \(\widehat M-\delta\) is within
\(\sqrt B/(128\sqrt D)\) of \(v_*-\delta\in K\).
The promised kernel has

\[
\operatorname{nd}_{\min}(K)>
\frac{\sqrt B}{\sqrt D}.
\]

Apply the released Corollary 11.15 to \(K\), target
\(\widehat M-\delta\), and rational squared radius
\(B/(4096D)\). It returns that unique kernel point, and hence \(v_*\).
The call keeps field degree \(n\), uses filtration rank \(r+1\),
and has quasipolynomial quantum cost for fixed \(r\).
All outputs are checked for coset membership and exact energy. Constant
repetition handles the isolation and oracle errors; the earlier last-layer
reduction then gives full exact SVP if this moment oracle has the required
uniform quasipolynomial cost.
The oracle must have a uniform running-time cutoff on every call; its
accuracy guarantee is only required on the promised yes instances used
above. Its rational output has polynomial bit length. Verification
prevents false positives on all other calls in the last-layer reduction.

The observable can also be written

\[
M(t)=t+\frac1{2\beta}\nabla_t\log Z(t).
\tag{13}
\]

This is the physical gradient. In input coordinates it is
\(M=t+(2\beta)^{-1}G^{-1}\nabla_t^{\rm coord}\log Z\).
Termwise differentiation follows from the same packing estimate.
At \(t=0\), symmetry makes this first moment zero; the displacement
is essential. The reduction avoids reconstructing an algebraic norm or
manufacturing many samples with the same hidden residue.

The missing step is **efficient normalized moment evaluation**, including
all state preparation and relative normalization. An additive estimate
of the unnormalized numerator and denominator is insufficient when
\(Z(t)\) is very small. No such complexity bound is proved here.
The [normalization calculation](MOMENT_NORMALIZATION.md) rules out the
direct centered-theta-envelope implementation: its amplification cost
is exponential even on the standard promised rank-one family.

The periodic-Gaussian derivatives in
[Hhan's coset-difference construction](https://arxiv.org/html/2609.02764v1)
motivated testing the known target rather than searching over targets.
The [2026 coherent Gaussian sampler](https://arxiv.org/html/2605.20133v1)
provides an explicit preparation/rejection construction for arbitrary
width, with cost depending on width and basis quality. Its quadratic
speedup alone does not bound the cost of (9) in our regime. These are
algorithmic ingredients to assess, not an invocation of an efficient
low-temperature Gaussian-state oracle.

**Removing an irrelevant large metric scale.** Compute the largest affine
energy modulus \(c_\delta\) from
[ODD_DUAL_CERTIFICATES.md](ODD_DUAL_CERTIFICATES.md). It is even. Put
\(a=\min(B,c_\delta/2)\ge1\), replace \(q\) by \(q/a\) and \(B\)
by \(B/a\), and apply the proof above. The energy spacing on the coset
is still at least two and the threshold is still at least one; global
integrality of the scaled metric is unnecessary. In original units,
the inverse temperature is \(2^{16}D^2/a\), and the recovery accuracy
remains \(\sqrt B/(256\sqrt D)\). This prevents a common integer
metric factor from artificially making the required exponent enormous.
It does not bound the remaining normalization on arbitrary inputs.

The deterministic Euclidean translation identities, radial gap
preservation and recovery error arithmetic are formalized in
fourteen lemmas in `lean/GeometricIsolation.lean`. Gaussian change of variables, Jensen,
the infinite packing bound and the full lattice/decoder instantiation
remain mathematical proofs in this note. The finite diagnostic
`experiments/geometric_isolation.py/json` uses exact rational Gram and
gap checks, alongside numerical Gaussian draws and finite-set weights.
Its offline minimum sets are verification data, not an oracle supplied
to the proposed algorithm; no efficient normalized-moment routine is
implemented.

The retained diagnostic has ten inputs and 320 directions; 308 meet the
explicit good-event inequalities. Every input has a successful unique
small-radius recovery check. This observed frequency is not used as a
proof of (5). The nonfree diagnostic uses the complete set of 1,024
minimum-three vectors, found by the explicitly exponential offline
`experiments/nonfree_minima.py`, rather than assuming one minimizing
orbit. The metric deformation has minimum 54 and is checked with the
same complete set. These minimum lists are used only by the verifier.
The local axiom report is `lean/geometric_isolation_audit.json`.
