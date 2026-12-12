# Exact all-outcome contraction of coherent lattice Gaussians

This is a positive state-conversion identity with an explicit probability
law. It requires two supplied coherent Gaussian states. It does not give
a factory for those states, a centered cooling algorithm on a prescribed
primitive coset, or an exact-SVP algorithm. No Lean formalization is asserted.

## State convention and exact operation

Let \(\Lambda\subset\mathbb R^D\) be a full lattice with a supplied
integer basis, and let \(\|x\|_G^2=x^{\mathsf T}Gx\) for a fixed positive
definite real metric. Equivalently one may use physical orthonormal
coordinates and omit the subscript. For an affine lattice \(C\), width
\(s>0\), and center \(t\in\mathbb R^D\), define
\[
 Z(C,s,t)=\sum_{x\in C}\exp\!\left(-\pi\|x-t\|_G^2/s^2\right),
\]
\[
 |\Gamma(C,s,t)\rangle=
 \frac1{\sqrt{Z(C,s,t)}}
 \sum_{x\in C}\exp\!\left(-\frac{\pi\|x-t\|_G^2}{2s^2}\right)|x\rangle.
 \tag{1}
\]
Thus the squared amplitudes, rather than the amplitudes, have Gaussian
parameter \(s\).

Take \(C_i=\Lambda+c_i\), widths \(s_i\), and centers \(t_i\).
Apply the reversible subtraction
\[
 U:|x\rangle|y\rangle\longmapsto|x\rangle|d=x-y\rangle.
 \tag{2}
\]
Set
\[
 \sigma^2=(s_1^{-2}+s_2^{-2})^{-1},\qquad
 \mu_d=\sigma^2\left(\frac{t_1}{s_1^2}
                 +\frac{d+t_2}{s_2^2}\right).
 \tag{3}
\]
Then the following is an exact identity of normalized states:
\[
 U\bigl(|\Gamma(C_1,s_1,t_1)\rangle
        |\Gamma(C_2,s_2,t_2)\rangle\bigr)
 =\sum_{d\in\Lambda+c_1-c_2}\sqrt{p_d}\,
       |\Gamma(C_1,\sigma,\mu_d)\rangle|d\rangle,
 \tag{4}
\]
where
\[
 p_d=
 \frac{\displaystyle
 e^{-\pi\|d+t_2-t_1\|_G^2/(s_1^2+s_2^2)}
 Z(C_1,\sigma,\mu_d)}
 {Z(C_1,s_1,t_1)Z(C_2,s_2,t_2)}.
 \tag{5}
\]
In particular \(\sum_dp_d=1\). Measuring \(d\) accepts every outcome
and leaves the first register in the stated pure Gaussian state. No
evaluation of either partition function is needed by the operation.

Indeed, on \(y=x-d\), completing the square gives
\[
 \frac{\|x-t_1\|_G^2}{s_1^2}
 +\frac{\|x-d-t_2\|_G^2}{s_2^2}
 =\frac{\|x-\mu_d\|_G^2}{\sigma^2}
  +\frac{\|d+t_2-t_1\|_G^2}{s_1^2+s_2^2}.
 \tag{6}
\]
For any \(d\in\Lambda+c_1-c_2\) and \(x\in C_1\), one has
\(x-d\in C_2\). The conditional support is therefore exactly
\(C_1\), and (6) proves (4)--(5), with the amplitude convention (1).

## Coordinates, circuits, and truncation

If \(x=c_1+Bz\), \(y=c_2+Bw\), with integer labels \(z,w\), then
(2) is simply
\[
 |z\rangle|w\rangle\longmapsto|z\rangle|z-w\rangle,
 \qquad d=c_1-c_2+B(z-w).
 \tag{7}
\]
There is no lattice membership test. On bounded integer registers this
uses polynomially many reversible arithmetic gates, with enough guard
bits to avoid modular wraparound. If the affine data, \(s_i^2,t_i\),
and the measured coordinates are rational with bounded bit lengths,
\(\sigma^2,\mu_d\) are computable exactly in polynomial bit cost.
Appending a register containing \(\mu_d\) is also reversible. The
subtraction itself uses neither \(G\) nor its eigenvalues.

The states in (1) have infinite countable support. An implementation
needs supplied finite-register approximations and tail/error bounds.
For input truncation sets \(S_i\subset C_i\), the exact finite version
has conditional support
\[
 S_1\cap(d+S_2),
\]
and Gaussian weights from (6) on that set; it is not literally the full
affine-lattice state in a rare truncated branch. If each supplied pure
state is within Euclidean error \(\varepsilon_i\) of its ideal state,
the joint output and its measured classical-quantum ensemble are within
trace distance at most \(\varepsilon_1+\varepsilon_2\). This global
bound does not give a uniform relative error for arbitrarily rare
individual outcomes. Their conditional error requires a probability
lower bound as well. Finite-register preparation of (1) is an input
obligation, not a consequence of the identity.

## Resource accounting and the center

For equal widths and zero centers,
\[
 \sigma=s/\sqrt2,\qquad \mu_d=d/2.
 \tag{8}
\]
If the input supports coincide, the output support remains that same
affine lattice. For general known centers at equal widths,
\(\mu_d=(t_1+t_2+d)/2\), so the operation can be repeated while
tracking every center exactly.

A balanced tree of depth \(k\), starting with width \(s\), returns
one state of width \(s/2^{k/2}\) on the original affine support,
conditioned on its full transcript. It consumes \(2^k\) initial
Gaussian states and \(2^k-1\) subtraction operations. Equivalently,
combining \(m\) equal-width inputs sequentially gives width
\(s/\sqrt m\), with a known transcript-dependent center. The coherent
form (4) is correlated with the outcome register; it does not make an
independent Gaussian copy available for reuse. No catalytic reuse or
reusable narrower-state factory is claimed.

The width concerns distance from \(\mu_d\), not distance from zero.
Translating the zero-center, equal-width output by \(-d/2\) produces
\[
 |\Gamma(C_1-d/2,s/\sqrt2,0)\rangle,
 \tag{9}
\]
whose affine support generally differs from \(C_1\).
For \(C_1=C_2=C=\Lambda+c\), restoring center zero without changing
the support by this translation requires \(d\in2\Lambda\).
The possible half-lattice center classes form
\((\tfrac12\Lambda)/\Lambda\), of cardinality \(2^D\).
The subtraction leaves the first position register unchanged, so after
discarding its outcome register its position-measurement law is exactly
the original law on \(C_1\); the fluctuating centers carry the
unconditional spread.

For a fixed primitive cyclotomic coset
\(C=\delta+\pi L\), use \(\Lambda=\pi L\) above. Although
\([L:\pi L]=2^r\), one still has
\([\pi L:2\pi L]=2^{rn}\). A method exploiting the small
\(\pi\)-quotient to correct the recorded centers efficiently on the
original coset has not been established. Equations (4)--(8) are the
verified positive primitive; that center correction is the remaining
operation needed for this particular route to centered cooling.
