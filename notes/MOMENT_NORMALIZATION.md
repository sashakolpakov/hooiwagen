The direct centered-envelope quantum rejection implementation does not
give the desired runtime for the moment reduction. This can already be
proved on the standard rank-one input. The stronger witness below also
rules out repairing this fixed proposal by an exact envelope alone.
A different proposal or an approximation argument is required; this is not a lower bound on
quantum primitive search.

For a coherent proposal with probabilities \(P(x)\), let
\(w(x)=e^{-\beta q(x-t)}\) on the target coset. A computable envelope
\(A\ge\sup_x w(x)/P(x)\) gives acceptance probability

\[
p=\frac{Z_C(\beta,t)}{A}.
\]

The corresponding amplitude-amplification construction pays
\(\Theta(p^{-1/2})\) calls, in addition to preparing the proposal
and computing the rotations. The product of centered one-dimensional
theta masses used in the standard Klein rejection envelope is at least
one. Its small absolute normalization cannot be ignored.
This is the normalization in the
[coherent Gaussian construction](https://arxiv.org/html/2605.20133v1#S3.SS3);
the following estimate concerns that envelope, not every use of its
proposal or every quantum sampler.

Take \(L=\mathbb Z[\zeta_{2D}]\) with coefficient metric, \(D\ge2\)
a power of two. Then \(K=(1-J)L\) is the even-sum sublattice,
\(C\) is the odd-sum coset, \(m=1\), and \(\lambda_1(K)^2=2\).
For \(0<\tau\le1/(16D)\),

Write \(\Theta_C(\tau)=\sum_{x\in C}\tau^{q(x)}\), so that
\(Z_C(\beta,0)=\Theta_C(e^{-\beta})\). Then

\[
\begin{aligned}
\Theta_C(\tau)
&\le\left(1+\frac{2\tau}{1-\tau}\right)^D-1\\
&\le\frac{2D\tau}{1-(2D+1)\tau}
\le3D\tau.
\end{aligned}
\tag{1}
\]

The first inequality uses \(k^2\ge|k|\) and drops parity. The
second follows from \((1+u)^D\le1/(1-Du)\) when \(Du<1\).
For the last, the denominator is at least \(13/16\).

For any displacement with \(\|t\|\le1/16\),

\[
q(x-t)\ge\tfrac12q(x)-q(t),\qquad
Z_C(\beta,t)\le e^{\beta/256}Z_C(\beta/2,0).
\]

At \(\beta=2^{16}D^2\), (1) applies to
\(\tau=e^{-\beta/2}\), and therefore

\[
\boxed{p\le3D\exp(-127\beta/256)}
\quad\text{whenever the chosen envelope }A\ge1.
\tag{2}
\]

The associated amplification cost is exponential in \(D^2\), despite
fixed ring rank and the original kernel promise. An additive estimate
of the numerator and denominator followed by division has the same
small-signal problem. The affine energy-grid scaling is one on this
input and does not change (2).

The standard input has direct product/parity algorithms, so (2) identifies
an unsuitable normalization, not a hard lattice. The next proof must
construct a different normalized evaluator or cancel the leading small
factor using computable target structure. Neither a polynomial energy
gap nor an arbitrary-width coherent sampling statement proves that
step. The full quasipolynomial exact-SVP target remains unproved.

The more favorable envelope that uses the actual reachable conditional
centers also fails on this standard input in the cyclic difference basis.
This tests a specific target-dependent repair of the centered bound.

Write \(H=\Pi^{\mathsf T}\Pi=L\operatorname{diag}(d_i)L^{\mathsf T}\),
\(c=-\Pi^{-1}\delta\), with one-based indices. The sequential Gaussian
proposal has conditional normalizers

\[
T_i(z_{>i})=\sum_{k\in\mathbb Z}
 e^{-\beta d_i(k-c_i+\sum_{j>i}L_{ji}(z_j-c_j))^2}.
\]

If each normalizer is bounded separately, the smallest such product
envelope is \(A_{\mathrm{sep}}=\prod_i\sup_{z_{>i}}T_i(z_{>i})\).
For rational data, set

\[
a_i=c_i+\sum_{j>i}L_{ji}c_j,\quad
p_i\mathbb Z=\mathbb Z+\sum_{j>i}L_{ji}\mathbb Z,\quad
\delta_i=\operatorname{dist}(a_i,p_i\mathbb Z),\quad
\ell=\sum_i d_i\delta_i^2.
\tag{3}
\]

The positive rational period \(p_i\) is computable by integer gcd after
clearing denominators. Each coordinate has a reachable conditional
center whose distance to \(\mathbb Z\) is \(\delta_i\). Therefore
\(A_{\mathrm{sep}}\ge e^{-\beta\ell}\). The tails used for these
separate maxima need not agree; discarding that dependence is the loss.

For the standard input, \(c_i=-1/2\). Exact elimination gives

\[
\begin{array}{c|c|c}
i&d_i&\delta_i\\\hline
1\le i\le D-2&(i+1)/i&0\\
D-1&D/(D-1)&1/D\\
D&4/D&1/2
\end{array}
\qquad\Longrightarrow\qquad
\boxed{\ell=\frac1{D-1}}.
\tag{4}
\]

Indeed, for \(i\le D-2\), the only nonzero entries below the
diagonal in column \(i\) are \(-i/(i+1)\) and \(1/(i+1)\), so
\(a_i=-1/(i+1)\) and \(p_i=1/(i+1)\). In column \(D-1\),
the entry is \(-(D-2)/D\), giving \(a_{D-1}=-1/D\) and
\(p_{D-1}=2/D\). The last column has no tail. The final theta
normalizer has two equally close terms, hence
\(A_{\mathrm{sep}}\ge2e^{-\beta/(D-1)}\). Thus at zero displacement,
for powers of two \(D\ge4\) and \(e^{-\beta}\le1/(16D)\),

\[
\boxed{p_{\mathrm{sep}}\le\frac{3D}{2}
 \exp\!\left[-\beta\left(1-\frac1{D-1}\right)\right].}
\tag{5}
\]

This remains exponential at our chosen temperature. Knowing the minimum
\(m=1\) does not change the ratio: shifting the energies by \(m\)
multiplies both the weights and every valid corresponding envelope by
\(e^{\beta m}\). Separate conditional-theta bounds in this basis
do not suffice. The stronger witness below also excludes repairing this
fixed proposal by an exact joint envelope alone. Formula (4) is
also checked over exact rationals in
[conditional_theta_envelope.py](../code/experiments/conditional_theta_envelope.py).

In fact the same witness gives a stronger, joint-envelope obstruction.
Take \(v=e_D\), so that
\(z=\Pi^{-1}(v-\delta)=(-1,\ldots,-1,0)\). At this single point,
all the local distances in (4) occur simultaneously. If

\[
r_i=(\Pi^{-1}v)_i+\sum_{j>i}L_{ji}(\Pi^{-1}v)_j,
\qquad f(v)=\sum_i d_i\operatorname{dist}(r_i,\mathbb Z)^2,
\]

then \(q(v)=1\) and \(f(v)=\ell\). For the actual Klein proposal
\(P\), \(w(v)/P(v)\) is the product of its conditional theta
normalizers along this one path. Consequently **every valid exact
rejection envelope for this fixed proposal** satisfies
\(A\ge e^{-\beta\ell}\), whether computed jointly or separately.

This persists for every displacement \(\|t\|\le1/16\). The LDL
residual map is an isometry into the weighted coordinate norm. Keeping
the same nearest integers and applying the triangle inequality gives

\[
f_t(v)\le(\sqrt\ell+\|t\|)^2
\le\ell+33/256,
\qquad A_t\ge e^{-\beta f_t(v)}.
\]

For every nonzero integer point,
\(\|x-t\|\ge(15/16)\|x\|\). Equation (1) therefore yields
\(Z_C(\beta,t)\le3D e^{-225\beta/256}\) at our temperature.
Since \(\ell\le1/3\) for \(D\ge4\),

\[
\boxed{p_t=Z_C(\beta,t)/A_t\le3D e^{-5\beta/12}.}
\tag{6}
\]

Thus improving the envelope alone cannot make this proposal an exact
low-temperature Gaussian preparer, even at the displaced targets of our
reduction. Changing the proposal, clipping negligible target mass for an
approximate sampler, or using another quantum construction is outside
this bound. An exact Gaussian preparer is stronger than the first-moment
approximation required for SVP; (6) is not a refutation of that objective.
