Gaussian odd dual seeds and their scalar orbits give a constant-conditioned
physical frame using only \(O(r+\log D)\) seeds. This is a positive
fixed-ring-rank preconditioning theorem. It does not prepare a shortest
vector or solve the resulting simultaneous odd-level optimization.
The proof below is mathematical, not a Lean theorem. Its block
normalization, concentration, coupling and perturbation calculations
have passed the separate architect audit.

Use a power of two \(n\ge2\), \(D=rn\), \(J^n=-I\), the primitive promise and
\(M,\Lambda=2M^*,\mathcal D_C,a,s\) from
[DUAL_GAUSSIAN_POOL.md](DUAL_GAUSSIAN_POOL.md). In particular

\[
a=2^{30}(D+1)^8,\quad s^2=a^2/B,\quad
\sigma^2=s^2/(2\pi),\quad
\mu=D_{\mathcal D_C,s},\quad
\rho=\mu_{\rm cover}(\Lambda)<2D/\sqrt B.
\]

Let \(\nu\) be the physically capped, valid odd-covector law in
[EXACT_PARITY_GENERATION.md](EXACT_PARITY_GENERATION.md), with

\[
\operatorname{TV}(\nu,\mu)\le3\varepsilon,\qquad
\|X\|\le s\sqrt D\,T,\qquad
\varepsilon=2^{-60}(D+1)^{-10}/100,
\quad T^2=\lceil\log_2(4D/\varepsilon)\rceil\le64(D+1).
\tag{1}
\]

The norm here is the physical dual norm. These assertions hold uniformly
conditional on the fixed valid fallback anchor used by that construction.
Subsequent seeds are independent conditional on the anchor.

Choose a deterministic seed count

\[
m\ge m_0:=4096\left(r+\lceil\log_2(100(D+1))\rceil\right),
\]

and independently sample \(\ell_1,\ldots,\ell_m\sim\nu\).
Define the integer matrix

\[
S=\sum_{i=1}^m\sum_{j=0}^{n-1}
 (J^{\mathsf T})^j\ell_i\ell_i^{\mathsf T}J^j.
\tag{2}
\]

With probability at least \(0.9\), uniformly over the anchor,

\[
\boxed{\tfrac12 mn\sigma^2G\preceq S\preceq2mn\sigma^2G.}
\tag{3}
\]

The default construction uses a separate frame batch with \(m=m_0\).
The proof below in fact leaves probability greater than \(0.98\)
before any separately budgeted failure in anchor construction, and
works for every deterministic \(m\ge m_0\). It does not assume a
union bound of \(m\) times a fixed approximation error stays small.

**Continuous orbit frame.** Work in physical orthonormal coordinates.
Under the physical Riesz identification of a covector \(\ell\) with
\(X\), one has \(\ell(J^jx)=\langle J^{-j}X,x\rangle\).
Thus the physical dual action is the inverse of the primal action;
replacing \(J\) by \(J^{-1}\) only relabels the blocks below and
does not change any bound. The input matrix need not be orthogonal in
its original coefficient coordinates.
The real orthogonal representation of \(J\) splits into \(n/2\)
distinct complex irreducibles, each with multiplicity \(r\). Its
angles are \(\theta_b=(2b+1)\pi/n\), \(0\le b<n/2\).
For an isotropic real Gaussian seed of covariance \(\sigma^2I\),
write its block as \(z=a+ib\in\mathbb C^r\); its real and imaginary
parts are independent \(N(0,\sigma^2I)\). The normalized variable
\(w=z/(\sqrt2\sigma)\) is standard proper complex Gaussian.

For a Hermitian matrix \(H\), write
\(\mathcal R(H)=\left(\begin{smallmatrix}\Re H&-\Im H\\
\Im H&\Re H\end{smallmatrix}\right)\).
Twirl one seed over \(j=0,\ldots,n-1\). Distinct-block terms vanish
by the sums of the nontrivial \(n\)-th roots associated to
\(\theta_b-\theta_c\) and \(\theta_b+\theta_c\).
The antilinear part of a single block also vanishes, giving

\[
\sum_{j<n}J^jYY^{\mathsf T}J^{-j}
\big|_b=\frac n2\mathcal R(zz^*)
=n\sigma^2\mathcal R(ww^*).
\tag{4}
\]

Thus for \(m\) continuous seeds, block \(b\) is
\(n\sigma^2\mathcal R(W_b)\), where
\(W_b=\sum_iw_{i,b}w_{i,b}^*\) is an \(r\times r\) complex
Wishart matrix with expectation \(mI_r\). In particular the full
frame expectation is \(mn\sigma^2I_D\); there is no additional
factor \(1/D\).

For a fixed complex unit vector \(u\),
\(u^*W_bu\) is a sum of \(m\) independent mean-one exponential
variables. Chernoff's inequality gives

\[
\Pr\left[|u^*(W_b/m-I)u|>1/8\right]\le2e^{-m/256}.
\]

A \(1/8\)-net of the complex unit sphere has size at most
\(17^{2r}\). The usual net comparison bounds a Hermitian operator
norm by \((1-2/8)^{-1}\) times the largest net quadratic form.
Union over all blocks therefore gives

\[
\Pr\left[\exists b:\|W_b/m-I\|_{\rm op}>1/6\right]
\le n17^{2r}e^{-m/256}<1/100.
\tag{5}
\]

On the complementary event the continuous frame \(S_Y\) satisfies
\(\tfrac56mn\sigma^2I\preceq S_Y\preceq\tfrac76mn\sigma^2I\).
This is where the seed count depends on the ring rank rather than the
ordinary dimension: each concentration problem has complex size \(r\).

**From continuous to discrete seeds.** The Voronoi coupling in the
pool theorem, composed with the \(3\varepsilon\) law approximation,
couples \(X\sim\nu\) to continuous \(Y\) such that
\(\|X-Y\|\le\rho\) except with probability

\[
\vartheta\le5\rho\sqrt D/s+3\varepsilon
\le 11(D+1)^{3/2}/a.
\]

This coupling need not be an algorithm. The physical cap (1) and
Cauchy--Schwarz on its bad event give

\[
\frac{\mathbb E\|X-Y\|^2}{s^2}
\le(\rho/s)^2+2\vartheta DT^2
 +\frac1\pi\sqrt{D(D+2)\vartheta}<10^{-5}.
\tag{6}
\]

Here \(\mathbb E\|Y\|^4=s^4D(D+2)/(4\pi^2)\).
For completeness, with \(k=D+1\ge3\), the three terms in (6) are
at most

\[
\frac4{2^{60}k^{14}},\qquad
\frac{1408}{2^{30}k^{9/2}},\qquad
\frac{\sqrt{11}}{\pi2^{15}k^{9/4}},
\]

whose sum is below \(10^{-5}\). Couple seed pairs independently.
For every deterministic \(m\), Markov's inequality yields

\[
\Pr\left[\frac1m\sum_i\|X_i-Y_i\|^2>10^{-3}s^2\right]<1/100.
\tag{7}
\]

No factor growing with \(m\) appears. For every physical vector \(x\),
the triangle inequality in the \(mn\)-coordinate orbit-evaluation
space gives simultaneously

\[
\left|\sqrt{x^{\mathsf T}S_Xx}
      -\sqrt{x^{\mathsf T}S_Yx}\right|
\le\sqrt{n\sum_i\|X_i-Y_i\|^2}\,\|x\|.
\tag{8}
\]

On (7)'s good event, the relative square-root error in units of
\(\sqrt{mn}\sigma\) is at most
\(\sqrt{2\pi/1000}<1/10\). Combining (5), (7), and (8) gives (3),
since \((\sqrt{5/6}-1/10)^2>1/2\) and
\((\sqrt{7/6}+1/10)^2<2\). The proof works uniformly for any
fixed fallback anchor satisfying (1), hence also after averaging over it.

**Exact certification and amplification.** A successful frame is
certifiable using only rational matrices. In fact (3) lies strictly
inside the looser rational bounds

\[
\boxed{\frac{mn s^2}{100}G\prec S\prec mn s^2G.}
\tag{9}
\]

For the lower bound use \(\pi<4\); for the upper use \(\pi>1\).
Exact rational LDL checks of both differences certify (9). Computing
the orbit matrices and checking their Gram identities has polynomial
bit complexity in the explicit input and seed batch. A failed check
is detectable and cannot yield a false frame certificate. Independent
capped attempts amplify constant success to \(1-\delta\) with
\(O(\log(1/\delta))\) attempts. Each attempt is available in
quasipolynomial quantum time at fixed ring rank through the established
odd dual sampler.

Use a separate fixed-size frame batch in the default algorithm. If
combining generation with the stronger arbitrary-fixed-\(m\) variant,
an adaptive stopping prefix is not automatically covered by this proof.
Use a deterministic cap, continue drawing to that cap, and check both
generation and (9) on the resulting batch.

**Representation consequence and limits.** Stack the orbit covectors
as rows of \(A\), so \(S=A^{\mathsf T}A\). Then (9) is a
bilipschitz embedding of the original physical metric into an explicit
integer level space, with constant distortion after known scaling.
The construction is valid for arbitrary original bases and nonfree
modules; no favorable original coefficient condition number is assumed.

Full real column rank does not by itself imply exact parity generation.
If the chosen seed differences also generate \(2M^*\), the simultaneous
oddness conditions are exact by
[EXACT_PARITY_GENERATION.md](EXACT_PARITY_GENERATION.md). Otherwise keep
an exact generating pool \(E\) separately: for a rational left inverse
\(F\) of the frame map, impose \(EFy\in(2\mathbb Z+1)^N\) on
\(y\in\operatorname{range}A\). Do not infer the exact primitive
coset merely from the frame inequalities.

The frame supplies a controlled physical representation. It does not
prepare an unknown short point in that representation, bound the
overlap of a chosen state with the low-energy set, or make a
coefficient-index QFT automatically act on lattice-point labels.
Those optimization/state-preparation obligations remain after this
preconditioning theorem.

The [conditioned odd-code representation](CONDITIONED_ODD_CODE.md)
combines a separate frame batch with an exact parity-generating pool
without losing constant conditioning. That representation retains the
same unresolved low-energy point-selection problem.

**Only \(O(r)\) seeds, with polynomial conditioning.** A second,
independently audited variant keeps the ambient ring rank bounded by
\(O(r)\), at the price of polynomial rather than constant frame
condition. Keep the same valid seed law and set

\[
m=2r+2,\qquad t=(100nr)^{-1}=(100D)^{-1}.
\tag{10}
\]

In one complex embedding block write the standard Gaussian seed
matrix as \(Z\in\mathbb C^{r\times m}\), so (4)'s continuous
block is \(n\sigma^2\mathcal R(ZZ^*)\). If
\(s_{\min}(Z)\le t\), choose a complex unit row relation whose
image under \(Z\) has norm at most \(t\). Some coefficient has
absolute value at least \(1/\sqrt r\). Projecting away the other
rows shows that this row has distance at most \(t\sqrt r\)
from their span. Conditional on the other rows, its squared distance
is Gamma-distributed with shape at least \(m-r+1=r+3\).
The elementary Gamma small-ball bound therefore gives

\[
\Pr[s_{\min}(Z)\le t]
\le r\,(rt^2)^{r+3}.
\]

Union over the \(n/2\) blocks bounds the failure of
\(S_Y\succeq n\sigma^2t^2I\) by
\((nr/2)(rt^2)^{r+3}<1/100\). For an upper bound,
\(\mathbb E\sum_i\|Y_i\|^2=mD\sigma^2\). Markov's inequality
gives, except with probability \(1/100\),

\[
S_Y\preceq n\sum_i\|Y_i\|^2I
\preceq100mnD\sigma^2I.
\]

There are now only \(m\le2D\) seeds, so the pointwise coupling
already succeeds for every seed except with probability
\(m\vartheta<1/100\) (in fact much smaller). On this event the
square-root perturbation in (8) is at most
\(\sqrt{mn}\rho\|x\|\). The chosen \(a\) ensures
\(\sqrt m\rho\le\sigma t/2\). Hence

\[
S_X\succeq\frac{n\sigma^2t^2}{4}I,
\qquad
S_X\preceq121mnD\sigma^2I.
\tag{11}
\]

For the upper bound use
\(\sqrt{x^{\mathsf T}S_Xx}\le
\sqrt{mn}\sigma(10\sqrt D+\rho/\sigma)\|x\|\)
and \(\rho/\sigma<1\). Combining the displayed estimates gives
success probability greater than \(0.9\), uniformly over the
fallback anchor. As before, exact rational LDL and independent
capped attempts provide sound certification and amplification.
The rational certificate can be chosen as

\[
\boxed{\frac{ns^2t^2}{64}G\prec S_X\prec32mnDs^2G.}
\tag{12}
\]

It has a certified upper-to-lower ratio

\[
\frac{2048mD}{t^2}
\le40\,960\,000D^4<2^{26}D^4.
\tag{13}
\]

Thus the frame itself needs only \(2r+2\) scalar-orbit generators,
independent of \(\log D\) and of coefficient height. This removes
the logarithmic growth of ambient ring rank from the frame step when
a polynomial condition bound is sufficient. The number of extra
generators needed for an exact parity code is a separate arithmetic
quantity; neither (10)--(13) nor the spectral certificate assert
exact parity generation or solve the low-energy optimization.
