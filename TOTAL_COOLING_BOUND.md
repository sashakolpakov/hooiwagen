# The total cooling bound: what is proved and what is still missing

This is the current critical-path ledger for a promised primitive input. It
supplies a genuine coherent warm start, a height-independent cooling schedule,
and an exact end-to-end success criterion. The presently specified
gcd/Hamming restoration filter does not meet that criterion.

Let \(n\ge2\) be a power of two, \(D=rn\), \(r\) fixed, and let \(L\) have
integral positive Gram matrix \(G\) and integral isometry \(J\), with
\(J^n=-I\). Put \(\pi=1-J\), and assume
\[
C=\delta+\pi L,\qquad \delta\notin\pi L,\qquad
\lambda_1(\pi L)^2>B\ge1.
\tag{1}
\]
Here \(B\) is an integer; a rational threshold can first be floored,
since \(q\) is integral. Let \(S\) denote the full input bit length.
No free module basis is assumed.
All Gaussian states below use probability weights
\(\exp(-\pi q(x)/s^2)\), and positive square-root amplitudes.

## 1. Exact determinant cutoff, before changing the primitive lattice

Compute the exact canonical filtration
\[
0=L_0\subsetneq L_1\subsetneq\cdots\subsetneq L_t=L
\]
by the released Corollary 9.9. Its output is an HNF description with a
sound certificate; it is not merely an approximate slope chain. Let
\(d_i=\operatorname{rank}_{\mathbb Z}L_i\),
\(e_i=d_i-d_{i-1}\), and
\(\Delta_i=\det\operatorname{Gram}(L_i)\), with \(\Delta_0=1\).
Choose the last index satisfying
\[
\Delta_i/\Delta_{i-1}\le B^{e_i},                          \tag{2}
\]
or choose \(W=0\) if there is none. Put \(W=L_i\).

Definition 11.1, Corollary 11.2, Lemma 11.5 and Lemma 11.6 of the released
paper prove, with exact constant one,
\[
\eta_{\det}(W)\le\sqrt B,\qquad
\operatorname{nd}_{\min}(L/W)>\sqrt B,\qquad
\{x\in L:q(x)\le B\}\subseteq W.                           \tag{3}
\]
Indeed the quotient slope scale \(\alpha_i\) has
\(\alpha_i^{2e_i}=\Delta_i/\Delta_{i-1}\); thus (2) uses only exact rational
comparisons. A short vector outside \(W\) would project to a nonzero vector
in \(L/W\) of length at most \(\sqrt B\), contradicting (3).

The term \(W\) is saturated and \(J\)-stable, has the same ring degree \(n\),
and has ring rank at most \(r\). Its Gram/action data have polynomial bit
length. This is not the saturated span of short vectors: in ring rank one
the filtration is \([0,L]\), and a NO instance can retain \(W=L\).

Compute \(C\cap W\) by integer linear algebra. If it is empty there is no
point of \(C\) of energy at most \(B\). Otherwise saturation gives
\[
W\cap\pi L=\pi W,\qquad C\cap W=\delta'+\pi W.              \tag{4}
\]
For the first identity, \(\pi x\in W\), \(x\in L\), implies
\(x\in\operatorname{span}_K W\cap L=W\).
From now on replace \(L,C,D\) by \(W,\delta'+\pi W,\operatorname{rank}_{\mathbb Z}W\).
The strict kernel promise survives.

For later global-shell arguments define, only after this cutoff,
\[
M=\pi W+\mathbb Z\delta'.
\tag{5}
\]
It is an integral \(R_n\)-submodule of the same rank as \(W\), with
\(2W\subseteq M\subseteq W\). On YES instances its global minimum
\(\mu=\lambda_1(M)^2\) lies in \(C\), and
\[
B/2<\mu\le B.
\tag{6}
\]
The lower bound follows from the quarter-turn argument applied to (1).
Also \(\eta_{\det}(M)\le2\eta_{\det}(W)\le2\sqrt B\), by duality and
\(M^*\subseteq\tfrac12W^*\).
The original affine set \(C\) need not equal \(\delta'+\pi M\); these
kernels must not be identified.

Primary interfaces:
[Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390);
[the exact cutoff characterization](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/proof/QL/Lattice/Filtration/Below.lean#L32);
[the smoothing bound](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/proof/QL/Lattice/Filtration/Below.lean#L41);
[short-vector containment](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/proof/QL/Lattice/Filtration/Below.lean#L64).
The printed rational selection algorithm is Lemma 11.6, p. 63.

## 2. A coherent warm Gaussian, with polynomial width relative to \(B\)

The released Theorem B(b) gives \(D\) independent vectors in \(W\), all of
length at most
\[
\Phi_D\eta_{\det}(W)\le16D\sqrt B.
\]
This is an independent set, not yet an integer basis. Let its columns in a
known basis of \(W\) be \(V\). The rational overlattice \(V^{-1}\mathbb Z^D\)
contains \(\mathbb Z^D\). Column HNF after clearing denominators gives it a
triangular basis whose coefficients have absolute value at most one.
Multiplying by \(V\) therefore gives an actual integer basis \(b_1,\ldots,b_D\)
of \(W\), with
\[
\|b_i\|\le16D^2\sqrt B.                                   \tag{7}
\]
This is polynomial-time HNF arithmetic, not a closest-vector computation.
Applying \(\pi\) gives a basis of \(\pi W\) of norms at most
\(32D^2\sqrt B\), since \(\|\pi\|\le2\).

Prepare a coherent broad Klein proposal on \(C\), using this basis and a
width such as
\[
s_0^2=2^{20}(D+1)^6B.                                    \tag{8}
\]
Every one-dimensional Gram--Schmidt Gaussian is then uniformly broad:
its normalized width is at least a fixed large multiple of \(D\).
Poisson summation makes all its shifted one-dimensional normalizers
uniformly flat. Their product lies within fixed constant bounds close to
its known width product.

The positive-amplitude coherent Klein circuit is explicit:
see Chevignard--Shen--Schrottenloher,
[Theorem 5 in the PDF, Theorem 3.2 in the HTML](https://arxiv.org/pdf/2605.20133).
Correct its product of one-dimensional normalizers by a diagonal rejection
rotation. The correction uses only those computable one-dimensional sums;
its acceptance is bounded below by a constant by the flatness just stated.
Its accepted state is the centered Gaussian on the affine set \(C\), to
arbitrary requested accuracy. This correction avoids increasing (8) when a
smaller final state error is requested. Finite truncation and angle
precision have polynomial bit/gate cost in the requested precision bits.
One may reduce \(\delta'\) to its known fundamental parallelepiped first;
no short representative is assumed.

Thus two coherent warm states cost quasipolynomial time at fixed ring rank,
including the short-vector and filtration calls. This conclusion does not
follow by coherently executing an arbitrary classical-output DGS sampler;
the explicit positive-amplitude preparation is essential.

## 3. Relative temperature suffices inside an occupied Gaussian scalar coset

Put \(I=J^{n/2}\), \(\Delta=(1+I)M\). Then
\[
\lambda_1(\Delta)^2=2\mu,\qquad 2M\subseteq\Delta.
\]
Fix a coset \(A=c+\Delta\) containing a GLOBAL shortest vector of \(M\).
It is antipodal. Set \(\varepsilon=1/(2D)\).

If \(v,w\in A\), \(v\ne\pm w\), and
\(q(v),q(w)\le(1+\varepsilon)\mu\), the two nonzero differences
\(v-w,v+w\in\Delta\) give
\[
|\langle v,w\rangle|\le\varepsilon\mu.
\]
Their normalized lines consequently have coherence at most \(\varepsilon\).
Were there \(D+1\) such lines, their Gram matrix would have diagonal one
and off-diagonal row sum at most \(D\varepsilon=1/2\). It would be positive
definite of rank \(D+1\), impossible in dimension \(D\). Therefore
\[
\#\{v\in A:q(v)\le(1+\varepsilon)\mu\}\le2D.               \tag{9}
\]

Distinct points of \(A\) have distance at least \(\sqrt{2\mu}\). Packing
balls gives, for \(t\ge1\),
\[
N(t):=\#\{v\in A:q(v)\le t\mu\}
\le(1+\sqrt{2t})^D\le3^Dt^{D/2}.
\]
For \(a=\beta\mu\ge8D^2\), Stieltjes integration and
\(\log t\le t-1\) bound the tail above \(1+\varepsilon\), divided by
\(e^{-a}\), by
\[
a\int_{1+\varepsilon}^{\infty}e^{-a(t-1)}N(t)\,dt
\le \frac{3^Da}{a-D/2}e^{-(a-D/2)/(2D)}
\le2\cdot3^De^{-4D+1/4}<1.
\]
Thus sampling the Gaussian on this occupied coset gives an EXACT global
minimum with probability at least
\[
\frac1{2D+1}.                                            \tag{10}
\]
There is no dependence on the numerical size of \(\mu\), or on an absolute
energy gap between competing short vectors.

Choose the final rational width in
\[
\frac{B}{32D^2}<s_k^2\le\frac{B}{16D^2}.
\tag{11}
\]
Equations (6) and \(\beta=\pi/s_k^2\) imply \(a>8D^2\).
Starting from (8), \(k=O(\log D)\) halvings of squared width suffice.

## 4. The actual total probability, copies, and gate cost

Consider a proposed two-output restoration cycle: two states at width \(s_j\)
give two states at \(s_{j+1}=s_j/\sqrt2\) on a heralded success. Let
\(p_j\) be its conditional success probability given all preceding successes.
For exact regeneration the whole path has probability
\[
P=\prod_{j<k}p_j.                                        \tag{12}
\]
Two copies suffice along a successful path. Failures generally consume them;
fresh whole-path restarts pay \(1/P\). There is no free recycling or free
amplitude amplification implicit in (12).

Suppose the accepted final primitive Gaussian is measured modulo
\(\Delta=(1+I)M\). This gives a Gaussian on its measured affine coset.
Let \(\omega\) be the conditional probability that the measured coset contains
a GLOBAL minimum of \(M\). Although every outcome is kept, occupation is not
automatic. Equation (10) gives joint exact-minimum probability at least
\[
\frac{P\omega}{2D+1}.                                    \tag{13}
\]
For example, here
\(\omega\) is the sum of the final theta masses of occupied cosets divided
by the theta mass of \(C\). Their number need not be small: there are
\(2^{D/2}\) cosets modulo \(\Delta\). Only \(I\), not generally \(J\),
stabilizes an individual one.

If \(T_{\rm warm}\) prepares the initial pair and \(T_j\) bounds each cycle,
whole-path restarts give the sufficient expected gate/copy bound
\[
O\!\left(
\frac{(2D+1)(T_{\rm warm}+\sum_jT_j)}{P\omega}
\right).
\tag{14}
\]
A proved explicit lower bound sets a finite repetition budget for bounded
error; final integral membership and energy checks reject false witnesses.
On NO instances the same capped work is performed, and there is no short
witness to accept. A failed budget is not a mathematical NO certificate.

With quasipolynomial \(T_{\rm warm}\) and polynomial per-cycle arithmetic,
the remaining total-success criterion is
\[
\boxed{\ \sum_j-\log p_j+\log(1/\omega)
       \le(\log S)^{O(1)}.\ }                            \tag{15}
\]
For the sharper cooling/occupation overhead target
\(O(\log n\log^*n)\), that same logarithmic loss must have this sharper bound.
Since \(k=O(\log n)\) at fixed rank, inverse-polynomial success in \(n\)
per round yields \(O(\log^2n)\) loss; it does not prove the sharper target.
The currently released warm-start algorithms themselves have a
quasipolynomial bound, so the sharper overhead alone does not improve their
whole-runtime exponent.

All state, truncation, and arithmetic errors must be budgeted for the entire
instrument including failure flags. If a lower bound for (13) is
\(\exp(-\operatorname{polylog}S)\), making the unconditional accumulated
error a small fraction of that bound needs only polynomially many precision
bits. Conditional accuracy of a rare branch must not be inferred from a
fixed unconditional error.

## 5. Why the current gcd/Hamming filter does not close (15)

For the deterministic root-orbit flattening operation, put
\(\beta=\pi/\sigma^2\), where \(\sigma\) is the output width. For a
half-lattice displacement \(h\), write
\[
 Z_h=\sum_{x\in C}e^{-\beta q(x+h)},\qquad
 A_h(x)=\frac1{2n}\sum_{a<2n}
          e^{-2\beta\langle x,J^ah\rangle}.
\]
Canonicalize the finite scalar orbit of \(x\), unprepare its explicitly
known shifted-Gaussian angular profile, and prepare the uniform profile.
This unitary uses \(2n\) known energies, with no global normalizer. Its
resulting amplitude at \(x\) is
\[
 Z_h^{-1/2}e^{-\beta(q(x)+q(h))/2}\sqrt{A_h(x)}.
\]
For a certified \(0<R_h\le\inf_{x\in C}A_h(x)\), a diagonal acceptance
amplitude \(\sqrt{R_h/A_h(x)}\) gives the exact centered target, with
success \(e^{-\beta q(h)}R_h Z_0/Z_h\).

The computable grid in the specified multiplier is
\[
g_h=\gcd_{\mathbb Q}\{2\langle e_i,J^ah\rangle\}_{i,a},
\]
with \(g_0=0\). The specified binary-code filter uses
\[
R_h=1+\theta_h(\cosh(\beta g_h)-1),\qquad0\le\theta_h\le1,
\]
and \(R_0=1\). Its exact pair success is
\[
p(\sigma)=
\left[\frac{Z(C,\sigma,0)}{Z(C,\sqrt2\sigma,0)}\right]^2
\sum_{h\in(\Lambda/2)/\Lambda}
 e^{-\beta(q(h)+q(h-\delta'))}R_hR_{h-\delta'},
\qquad \Lambda=\pi W.
\tag{16}
\]
Indeed half-sum/difference on two centered width-\(\sqrt2\sigma\)
inputs, followed by half-lattice class measurement and translations to
\(C\), gives the two shifted states with shifts \(h,h-\delta'\).
The branch probability is \(Z_hZ_{h-\delta'}/Z(C,\sqrt2\sigma,0)^2\).
Multiplying by the two conditional acceptance probabilities cancels both
shifted normalizers and gives (16). The circuit does not enumerate these
\(2^D\) classes. The bound below uses only \(0\le\theta_h\le1\), so
it applies to every certified multiplier of this displayed form.

Let \(\lambda^*=\lambda_1(W^*)\), and let \(m=\min_Cq\).
For \(h\ne0\), \(2h/g_h\in W^*\), so
\[
g_h\le2\sqrt{q(h)}/\lambda^*,\qquad
q(h)-g_h\ge-1/(\lambda^*)^2.
\]
Also \(R_h\le e^{\beta g_h}\), while termwise comparison gives
\(Z(C,\sigma)/Z(C,\sqrt2\sigma)\le e^{-\beta m/2}\).
Therefore, for EVERY basis and transversal,
\[
\boxed{\ p(\sigma)\le
2^D\exp[-\beta(m-2/(\lambda^*)^2)].\ }                    \tag{17}
\]
There is already an explicit growing promised counterfamily to a uniform
bound for this multiplier: the induced nonfree family in
[NONFREE_RECOVERY.md](NONFREE_RECOVERY.md) has ring rank one, growing
power-of-two degree, is unimodular, and has \(m=3\),
\((\lambda^*)^2=3\), and primitive-kernel minimum \(4\). Taking \(B=3\)
satisfies (1), while (17) is exponentially small in \(D^2\) at the target
temperature. Its canonical cutoff is the whole lattice.

The audited polynomial-height dense primal/dual family has
\(m(\lambda^*)^2=\Omega(D^2)\); rank-one semistability means the determinant
cutoff does not remove that family. At the relative cold width above,
(17) is \(\exp(-\Omega(D^2))\). This is invariant under common metric scaling
and survives removal of Gram content or affine energy-grid divisors.
See [ODD_DUAL_TRANSFERENCE_BOUNDARY.md](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)
for the dense-family arithmetic and height bounds.

Thus the specified gcd/Hamming multiplier, even with deterministic orbit
flattening, does not prove a universal quasipolynomial cycle. This refutes
that multiplier's bound, not an optimal joint orbit bound, approximate
energy-window restoration, or other quantum operations.

The weakest useful replacement need not regenerate exact full Gaussian
states or supply uniform lowest-shell moments. It must transport enough
probability onto actual short vectors, with the total probability and gate
cost satisfying (15). Any direct short-mass factory or different coherent
support-conversion operation with that bound would suffice; the present
recovery and precision reductions add no remaining obstacle.

## 6. A verified descent alternative: retries add instead of multiplying

There is a weaker algorithmic target that does not require a successful
Gaussian path, a spectral gap between different minima, or occupation
selection. Work on the fixed module \(M=K+\mathbb Z\delta\) from (5).
Every nonzero point of \(M\) of energy at most \(B\) lies in \(C\),
because the other additive coset is \(K\), whose nonzero minimum exceeds
\(B\). Intermediate anchors need not remain in \(C\).
Let \(\kappa\ge2\) be an integer bounded by a polynomial in
\(D\). The missing constructor would take an actual known point
\(a\in M\setminus\{0\}\), \(q(a)>B\), and, on promised YES inputs, produce with
probability at least \(p>0\) a point \(v\) satisfying
\[
 v\in M\setminus\{0\},\qquad
 0<q(v)\le B\quad\text{or}\quad
 q(v)-B\le(1-1/\kappa)(q(a)-B).
 \tag{18}
\]
It must have uniformly bounded cost \(T_{\rm step}\), including every
preparation, normalization and exact validation, on all inputs. Equation (18) is checked
exactly before changing the stored point. The constructor is allowed to
fail, or to output points that fail this check.

The short basis in Section 2 also supplies the initial point, without
Gaussian preparation. Write \(\delta'\) in the rational basis
\(\pi b_1,\ldots,\pi b_D\), round its coordinates to integers, and
subtract the corresponding kernel point. The resulting \(a_0\in C\)
obeys
\[
 q(a_0)\le\frac{D^2}{4}\max_i\|\pi b_i\|^2
 \le256D^6B.
 \tag{19}
\]
It is nonzero because \(0\notin C\). Its construction is exact rational
arithmetic and uses no closest-vector oracle.
Every subsequently accepted energy is at most \(E_0\). Positive
definiteness and the polynomial-bit integral Gram matrix therefore bound
all stored coordinate bit lengths polynomially in \(S\); the step bound
must be uniform over all such adaptively chosen points.

Put \(E_0=q(a_0)\), and let \(b_0\) be the binary length of the positive
integer \(E_0\). Unless the initial point already solves the query, after
\[
 T=\kappa(b_0+1)
 \tag{20}
\]
accepted contractions the positive excess would be smaller than one:
\[
 q(a_T)-B\le(1-1/\kappa)^T(E_0-B)<1.
\]
Integrality therefore forces \(q(a_T)\le B\), and the fixed kernel
promise then gives \(a_T\in C\). In particular the required
number is \(O(\kappa(\log B+\log D))\), polynomial in full input length.
It is not generally \(O(\log D)\); the height-independent count in
Section 3 belongs to the relative-temperature schedule.

Retry each stored point independently until a checked contraction occurs.
The expected work on a promised YES input is at most
\[
 T_{\rm init}+T\,T_{\rm step}/p.
 \tag{21}
\]
For a uniform bounded-error algorithm, choose an explicit lower bound
\(p_0\le p\), and cap retries at
\[
 R=\left\lceil p_0^{-1}\log(T/\varepsilon)\right\rceil
 \tag{22}
\]
per point, or use any computable integer upper bound on this expression.
Binary lengths give such a bound without an exact transcendental ceiling.
Conditional on every past history, the probability that one
stage exhausts its cap is at most \((1-p_0)^R\le\varepsilon/T\).
A union bound gives success at least \(1-\varepsilon\), with uniform
cost \(T_{\rm init}+TRT_{\rm step}\). On NO or unpromised inputs the same
caps apply. Every accepted answer is checked; budget exhaustion is an
algorithmic failure flag, not a certificate of infeasibility.

Thus a constructor with \(T_{\rm step}/p_0\) quasipolynomial in \(S\)
would close the primitive solver, and hence exact SVP through
[the existing reduction](PRIMITIVE_COSET.md). If that ratio has the sharper
form \(n^{O(\log^*n)}\operatorname{poly}(S)\), the descent overhead
preserves that form, although the currently invoked preprocessing has only
a quasipolynomial bound.

One sufficient two-output inequality is
\[
 v_+,v_-\in M\setminus\{0\},\qquad
 q(v_+)+q(v_-)\le q(a)+\sqrt{Bq(a)}.
 \tag{23}
\]
Indeed \(\sqrt{BE}\le(E+B)/2\) implies
\(\min(q(v_+),q(v_-))-B\le\tfrac34(E-B)\), so \(\kappa=4\)
works. A constructor can certify the squared-root inequality by exact
rational squared comparisons, or simply use the rational contraction
test (18). No such constructor has been proved for general invariant
metrics. Coefficient rounding and scalar-orbit amplitude preparation
alone do not establish (18) or (23).

The [relative random-displacement lemma](RELATIVE_TILT_DESCENT.md) now
gives an isolated improving point of \(C\) with probability greater than
\(3/4\), with \(q(v)<(q(a)+B)/2\). Its explicit quadratic margin also
gives a sufficient normalized-Gaussian temperature. This proves a
geometric descent target; the uniform cost of obtaining that closest
point or normalized state is still missing. At late stages the required
relative inverse temperature can grow like \(B/(q(a)-B)\).
Its proof uses the anchor only through its known energy \(E>B\), so it
continues to apply when the current anchor lies in \(M\setminus C\).

The [finite two-reflection proposal](ANCHOR_GREEN_PROPOSAL.md) now
supplies an explicit finite quantum trial, followed by ordinary point
measurement and exact verification. A fixed walk-length law dominates
the earlier weak-inverse proposal; no inverse postselection, character
projection or normalized cold Gaussian is needed. Zero outcomes are
rejected. Its general probability of a verified contraction in (18)
is still unproved.

**Current proof target.** Construct (18) at the stated total cost, or
construct a direct short-mass transport meeting (15). These are alternative
routes; neither is supplied by the preprocessing or recovery lemmas.
