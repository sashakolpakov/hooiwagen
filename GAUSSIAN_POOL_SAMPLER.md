The finite pool in [DUAL_GAUSSIAN_POOL.md](DUAL_GAUSSIAN_POOL.md) can
be generated in quasipolynomial quantum time at fixed ring rank, using
the released shifted-Gaussian sampling theorem. This is a reduction to
a finite real feasibility problem, not an algorithm for solving that
problem. The sampler matching and analytic pool theorem have passed
independent mathematical review. No new Lean implementation is asserted.

Assume ring degree \(n\ge2\), \(D=rn\),
\(K=(1-J)L\), \(C=\delta+K\ne K\), and the original promise
\(\lambda_1(K)^2>B\ge1\), with integer \(B\).
Put \(M=K+\mathbb Z\delta\). It is an \(R_n\)-submodule,
because \(J\delta=\delta\bmod K\). Quarter-turn shortening gives
\(\lambda_1(M)\ge\lambda_1(L)>\sqrt{B/2}\).
The conductor-two base case has bounded integer dimension and is
handled separately.

Compute a parity covector \(\ell_0\in\mathcal D_C\) by linear
algebra over \(\mathbb F_2\); its original integral coordinates can
be chosen in \(\{0,1\}\). As proved in the pool note,

\[
\mathcal D_C=\ell_0+\Lambda,\qquad \Lambda=2M^*\subseteq L^*.
\]

An integer basis of \(M\), hence a rational dual basis and an integer
basis of \(\Lambda\), is computable by Hermite normal form. In
that basis the dual Gram matrix is rational, its scalar action is the
integral action induced by \(J^{\mathsf T}\), and its ring rank is
still \(r\). The original integral basis and its condition number
do not change this rank statement.

The released [module-lattice interface](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L35)
allows rational Gram matrices; integrality there concerns the scalar
action. Its [Theorem B(d) interface](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L450)
accepts an arbitrary rational target, squared width and statistical
error. With target \(-\ell_0\), translating the sampled point by
\(\ell_0\) gives the desired shifted law.

For every nonzero sublattice \(W\subseteq\Lambda^*=\tfrac12M\),
Minkowski's elementary bound gives

\[
\operatorname{nd}(W)\ge
 \frac{\lambda_1(W)}{\sqrt{\operatorname{rank}W}}
 \ge\frac{\lambda_1(M)}{2\sqrt D}.
\]

Using the released definition of determinant smoothing,

\[
\eta_{\det}(\Lambda)
 \le\frac{2\sqrt D}{\lambda_1(M)}
 <\frac{2\sqrt{2D}}{\sqrt B}.
\tag{1}
\]

Choose the pool note's \(a=2^{30}(D+1)^8\) and squared width
\(s^2=a^2/B\), which is rational. For the rational choices

\[
p_0=2^{-60}(D+1)^{-10},\qquad\varepsilon=p_0/100,
\]

one has \(p_0\le p_*\). The released width factor is
\((\sqrt D+\sqrt{14\log(2/\varepsilon)})/\sqrt{2\pi}\).
Together with (1), it is far below \(s\) for every \(D\ge2\).
The theorem therefore supplies independent samples from a fixed law
\(\nu\) at total-variation distance at most \(\varepsilon\)
from \(\mu=D_{\mathcal D_C,s}\), within its stated
\(\operatorname{poly}_r(\ell)n^{O_r(\log n)}\) bound. The
sampling program's rank parameter is \(r+1\), still fixed.

Finite coefficient sizes can be enforced without a new rejection cost.
Set \(T^2=\lceil\log_2(4D/\varepsilon)\rceil\), and let
\(F\) require valid odd-covector membership and

\[
\ell_i^2\le\max\{1,s^2G_{ii}T^2\}\quad(1\le i\le D).
\]

All comparisons are rational integer comparisons. The pool note's
moment bound gives \(\mu(F^c)\le\varepsilon\). Replace any
sample outside \(F\) by the fixed valid covector \(\ell_0\).
Calling this deterministic map \(T_F\), data processing gives

\[
\operatorname{TV}(T_F\nu,\mu)
\le\operatorname{TV}(\nu,\mu)+\mu(F^c)
\le2\varepsilon.
\tag{2}
\]

Every resulting sample is valid and has polynomial coefficient bit
length. No postselection, retry loop, or union bound multiplying
statistical error by the number of samples is required.

In a NO instance every strip range
\(\{\ell:|\ell(x)|<1\}\), \(q(x)\le B\), has measure at
least \(p_*-2\varepsilon\ge p_0/2\) under the output law.
These ranges have VC dimension at most \(16(D+1)\), by the Sauer
bound for an intersection of two halfspaces. The epsilon-net theorem
therefore gives a sample count polynomial in \(D\) and
\(\log(1/\delta)\) that simultaneously excludes every real point
of \(q\le B\), with probability at least \(1-\delta\).
In a YES instance every actual \(v\in C\) satisfies every sampled
constraint with certainty, since all output covectors are valid.

Consequently promised primitive decision reduces, in quasipolynomial
quantum time at fixed ring rank, to feasibility of polynomially many
rational quadratic inequalities

\[
q(x)\le B,\qquad \ell_i(x)^2\ge1.
\]

The reduction has one-sided error: a YES instance is always feasible;
a NO instance is infeasible with high probability. All descriptions
have polynomial bit length. Solving this nonconvex real feasibility
problem remains unproved. A uniform polylogarithmic-degree SOS or
preordering shortcut for odd-square inequalities is now excluded by
the [all-odd-covector boundary](ODD_DUAL_TRANSFERENCE_BOUNDARY.md).
The positive [conditioned odd-code form](CONDITIONED_ODD_CODE.md)
retains exact integer levels and has a separate, still-unproved
quantum optimization step.
