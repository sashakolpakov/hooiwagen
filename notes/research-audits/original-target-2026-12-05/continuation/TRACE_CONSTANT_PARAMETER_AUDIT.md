# A small improvement by optimizing the existing trace parameter

The [existing trace proof](../../../TRACE_BOUND_EXACT_SVP.md) establishes its asymptotic Laguerre estimate for every fixed positive rational `u=a/k`, not just the stated choice `u=1/3`. Its threshold is
\[
 c(u)=\sqrt e\,(1+u)^{(1-u)/2}
                   u^{u^2/(2(1+u))}.
\]
For every fixed `c<c(u)`, a sufficiently large constant polynomial degree makes the evaluation-times-volume estimate strictly less than one. The same scalar filtration and prescribed-norm reconstruction then list the whole rank-one ball. No rational-cap membership or shift is needed. This is a parameter improvement to the existing proof, not a new decoding algorithm.

Set `u=629/2000`. The independently checked expression gives
\[
 c_{\rm tr}=1.73361051682307\ldots,\qquad
 \alpha_{\rm tr}=\frac{\log_2(2c_{\rm tr})}{8}
                =0.2242224763220\ldots .
\]
Consequently the four-block [critical-band algorithm](CRITICAL_BAND_QUANTUM_RANGE.md) works for every fixed `α<α_tr`. Its older `0.22420665…` range remains valid but is no longer the sharpest recorded parameter choice. Fixed slack below the threshold remains essential for a uniform complexity bound.

For an independent calculus check, if `l(u)=log c(u)`, then
\[
 l'(u)=\tfrac12\left[-\log(1+u)+\frac1{1+u}
           +\left(1-\frac1{(1+u)^2}\right)\log u\right],
 \qquad l''(u)=\frac{\log u}{(1+u)^3}.
\]
Thus `l'` decreases on `(0,1)`, increases on `(1,∞)`, starts at `1/2`, and tends to zero from below at infinity. There is a unique maximum. Certified derivative signs put it between `0.31` and `0.32`. The tangent at `629/2000` has negative slope; its value at `0.31` bounds the maximum on that interval. The peer's ball-arithmetic certificate gives `max c(u)<1.733611`. This upper bound concerns this one-parameter asymptotic estimate, not all possible trace decoders or auxiliary polynomial metrics. [Certificate and nonrational-shift investigation](../../../NONRATIONAL_SHIFTED_TRACE.md)

An [independent 256-bit replay](nonrational-laguerre-audit/README.md) brackets the unique maximizer by 160 certified bisections and gives
\[
 u_*=0.31448086940763459019\ldots,\quad
 c_*=1.73361051698464779156\ldots,\quad
 \alpha_*=0.22422247633882097050\ldots .
\]
For every fixed `α<α_*`, continuity supplies a fixed positive rational `u` with `α<log₂(2c(u))/8`. The algorithm therefore reaches the full strict range below this supremum, not only the displayed simple rational choice. Its threshold exceeds that of `629/2000` by less than `1.7·10^(-11)`. The same replay independently verifies all 403,202 shifted determinant pivots and the factorial sum; it does not run the quantum decoder.

The relative-norm transitivity audit continues to apply with `c_tr` in place of its earlier constant: four is still the best dyadic folding index, and the hard `B=2^n` rail fails the test at every total index. The index-two child coset and the distinction between a bounded cardinality and an efficiently constructed list are unchanged.
