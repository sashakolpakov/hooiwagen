# Using earlier empty scores to read a native word

At the first occupied score, every earlier score gives a histogram with a known zero coefficient at the origin. These histograms can remove nuisance discrepancies from the current score. One linear system finds the cancellations, the remaining polynomial filters and the physical information they certify. On a degree-eight native input the earlier rows reduce the required univariate filter degree from two to zero and recover all eight physical digits.

## The branch and its data

Let \(V(x)=\sum_i a_i x_i\), where \(a_i\) is the centered integer representative of \(\omega^i\bmod p\). A physical word is native exactly when \(V(x)=c\) for some integer multiple \(c\) of \(p\). At a positive physical grade \(e\le B\), one may take \(|V(x)|\le e\max_i|a_i|\). Thus there are \(O(B+1)\) possible targets. Try every target and every value of a bounded additive score. Input-only weights isolate a unique minimum at its extremal score with constant probability. Reverse the weights if the extremum sought is the maximum. [Low-weight shell isolation](LOW_WEIGHT_SHELL_ISOLATION.md)

Consider the trial at the least occupied score \(s\) of the minimum grade, with \(c\) equal to the raw target of the isolated word \(f\). For marks \(1,x_1,\ldots,x_n\), literal indicators, or other marks with a priced transfer, form the *formal* current Laurent histograms

\[
 H_m(X)=\sum_{q(x)=e,\,T(x)=s}\phi_m(x)X^{V(x)-c}.
\]

Their coefficients at zero are \(\phi_m(f)\). One may require \(V(x)\equiv c\bmod M\) for a chosen affordable \(M\) throughout this trial. It retains every word with the trial's exact target. Use earlier-score histograms \(G_i\) from the same positive grade with any of the available marks. All have zero constant coefficient. This also allows histograms from earlier scores using other lifts of the native prime row and other integer targets divisible by \(p\). A true word for any of those targets would contradict the choice of \(s\). All histograms and their costs must be specified from the input for each trial.

## Simultaneously acquiring the equations on the word

Bound all Laurent supports by \([-H,H]\) and choose a prime \(l>2H\), also exceeding twice the largest possible absolute digit when recovering physical integers. Work over \(k=\mathbb F_l\). For a written degree cap \(K\), let \(E=X\,d/dX\). Find the full \(k\)-linear space of identities

\[
 \sum_m P_m(E)H_m+\sum_i Q_i(E)G_i=d,
 \qquad \deg P_m,\deg Q_i\le K,\quad d\in k.                 \tag{1}
\]

Since \(E X^v=vX^v\) also for negative integers \(v\), the coefficient at zero in (1) gives

\[
                      \sum_m P_m(0)\phi_m(f)=d.              \tag{2}
\]

Compute (2) for a basis of the identity space. For physical digit marks these are simultaneous affine linear equations. If \(r\) physical digits remain free after elimination, try their \((2\lfloor\sqrt{B}\rfloor+1)^r\) possible values and solve for the other digits. Center the residues and verify the original word, its score and energy. Binary marks give \(2^r\) candidates on an injective bit encoding. Charge this cost only when using the cut, with an input-chosen cap on the enumeration. At a wrong trial the earlier rows may contain native words or the current origin may contain several. Successful outputs still pass the original physical checks. A failed branch gives no global emptiness conclusion.

Here is a sufficient condition for reading one mark. On all nonzero discrepancies suppose its coefficient function \(h(v)=[X^v]H_m\) is a linear combination over \(k\) of earlier coefficient functions \(g_i(v)=[X^v]G_i\), apart from a set of at most \(K\) discrepancy values. Neither the combination nor the exceptional values need be supplied. If those values form \(S\), the polynomial

\[
                       A(Z)=\prod_{v\in S}(1-Z/v)
\]

has \(A(0)=1\). Use \(P_m=A\) and \(Q_i=-a_i A\) for the hidden combination coefficients \(a_i\). This proves existence of an identity giving exactly \(\phi_m(f)\), which the linear system acquires. More generally, if off the exceptions \(h(v)=\sum_i b_i(v) g_i(v)/a(v)\) and \(a(0)\ne0\), multiply through by \(A(v)a(v)/a(0)\). The degree budget now includes the degrees of the supplied bounds on numerator and denominator degrees. The same reasoning applies to a linear combination of current marks, giving a preserving cut when only that combination is affordable. The cost can be small even when every individual histogram occupies a large fraction of the nonzero discrepancies. The existence of enough such relations at the isolated score remains a property of the input.

## Computing the identity space without enumerating discrepancies

Let \(U=(K+1)(\#\{H_m\}+\#\{G_i\})+1\). There are \(U\) Laurent columns in (1), including the constant column. Select a uniform nonzero \(\alpha\) in an extension \(k'\) with

\[
                     |k'|-1>2H\,l^U/\delta .
\]

Evaluate every column there. For any coefficient vector in \(k^U\) which does not give a formal identity, multiplying its Laurent discrepancy by \(X^H\) gives a nonzero polynomial of degree at most \(2H\). A union bound over all \(l^U\) vectors shows that the kernel of the evaluated columns agrees with the formal identity space with probability at least \(1-\delta\). Expand the evaluated columns in a common basis of \(k'/k\) and compute their kernel **over \(k\)**. Coefficients in the extension would not satisfy this guarantee. A field extension of degree \(U+O(1+\log_l((2H+1)/\delta))\) suffices. At small diameter, using more than \(2H\) distinct nonzero base-field points instead is deterministic whenever enough points are available.

The transfer stores, on each relevant energy, score and optional small residue, the values \(\sum \phi(x) v^j\alpha^v\) for \(0\le j\le K\), initially using the partial raw integer row as \(v\). Adding a digit with raw contribution \(a\) multiplies by \(\alpha^a\) and translates the powers by the binomial theorem. A physical coordinate mark is inserted at its own site. Translation by the target \(-c\) uses the same operation at the root. These are the univariate raw-row moments with one multiplicative evaluation attached. Plain truncated moments alone do not certify the Laurent identity. Negative powers are inexpensive by inversion and binary exponentiation. The cost is polynomial in the number of marks and transfers, \(n,B,K,M\), the **numerical** score-counter width, \(U\), \(\log(2+H)\) and \(\log(1/\delta)\). The digit transfer assumes the native physical energy is additive. An extra path-dependent mark or a different metric needs its own transfer cost. [Physical discrepancy moments](CAPPED_NATIVE_NORM_LAGS.md) · [Finite-field Laurent evaluation](ISOLATED_SHELL_READOUT.md)

A prime of the required bit length can be found by randomized sampling in a dyadic interval above the bounds and primality testing. A uniformly sampled monic polynomial of the specified extension degree, tested for irreducibility over \(k\), gives an extension with expected polynomial bit cost. Cap the trials with a visible failure flag and include the confidence cost. Allocate \(\delta\) across the trials actually used. This prices finding the equations and establishes their stated confidence. It does not bound the residual dimension of (2).

## Native replay

The replay takes \(n=8,p=337,\omega=191\), grade six, \(M=29\), and seed-four score weights \((-1,0,-3,2,3,-2,-3,-3)\). The fixture, seed and auxiliary modulus were chosen in a small search. The production run receives those inputs and tries all attainable ambient scores and allowed carries. It computes the unmarked and eight coordinate evaluations. For each fixed small residue \(r\), it uses exponent \((V-r)/29\). An integer carry updates that exponent at each site. All compressed exponents lie in an interval of width 61, so 62 distinct evaluations over \(\mathbb F_{65537}\) make the linear algebra exact.

The run used 8,611 digit transitions, covered 33 ambient scores and tested 127 nonempty score/carry pairs. The first verified score was \(-7\) at target \(-337\). Earlier scores supplied rank 12 from at most 81 marked columns. Degree zero in (1) recovered

\[
                      f=(-1,0,0,0,-2,1,0,0).
\]

A separate physical-ball enumeration, run afterward, confirmed minimum six, sixteen minima, and the unique word at the least native score. In the winning slice the three raw discrepancies were \(0,174,377\), each with multiplicity one. Without earlier columns the unmarked filter must vanish at both distinct nonzero values, which requires degree at least two. This small slice also permits direct enumeration. [Run the exact replay](../code/experiments/prior_score_discrepancy.py)
