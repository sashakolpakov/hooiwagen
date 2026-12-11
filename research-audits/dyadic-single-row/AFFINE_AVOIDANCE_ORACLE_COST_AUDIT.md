# Which optimization remains after compressing a forbidden coset

Alexander Kolpakov

[Affine submodule avoidance at all binary heights](AFFINE_SUBMODULE_AVOIDANCE_AT_ALL_BINARY_HEIGHTS.md) gives polynomially many same-field affine CVP queries with \(O(\log D)\) additional ring tracks, independently of the numerical index of the forbidden ordinary lattice. The record scaling, relative transference, carry separation, and scalar digit floor supply an oracle reduction. The following exact comparisons identify what its calls still require. None is a complexity lower bound for unrestricted homogeneous SVP.

The subsequent [approximate-setup refinement](APPROXIMATE_SETUP_FOR_AFFINE_AVOIDANCE.md) removes the initial exact CVP, exact flag SVPs, and exact dual queries using priced approximation algorithms. The comparisons below describe the original exact setup, not unavoidable calls of that refinement. The final augmented affine optimization still requires its own solver.

## Index two already retains arbitrary affine ideal CVP

Let \(I\) be any fractional ideal of the dyadic cyclotomic ring \(O=\mathbb Z[\eta]\), with any positive invariant metric and rational target \(t\). Put \(\pi=1-\eta\) and \(C=\pi^{-1}I\). Since \(N(\pi)=2\), the quotient \(C/I\) has order two. Forbid its unique nonzero coset \(a+I\). Then
\[
                         C\setminus(a+I)=I.                 \tag{1}
\]
Thus the permitted closest-point problem is exactly the original CVP on \(I\), with the same target, metric, and degree, and without any extra track. Ideal scaling and a representative of the nonzero coset are obtained by rational arithmetic and HNF. Small forbidden index does not by itself make avoidance easy. This identity does not convert affine CVP hardness into homogeneous SVP hardness.

## The first flag is not covered by a constant-radius decoder

The scale flag starts by finding a shortest nonzero word of the original \(C\). It implements this through at most \(D\) affine cosets of marked lattices \(\Lambda\) satisfying \(2C\subseteq\Lambda\subseteq C\). Write \(g(C)=\operatorname{covol}(C)^{2/D}\) in the physical metric. Every such direction obeys
\[
 \operatorname{nd}_{\min}(\Lambda)^2
       \le\operatorname{covol}(\Lambda)^{2/D}
       \le4g(C).                                            \tag{2}
\]
For \(\mu(C)>4g(C)\), every branch containing an original minimum therefore has target distance \(\sqrt{\mu(C)}>\operatorname{nd}_{\min}(\Lambda)\). It is outside the guaranteed radius \(\operatorname{nd}_{\min}(\Lambda)/\gamma\) of the bounded-radius affine procedure for every \(\gamma>1\). This checks the actual minimum-bearing branches, not just an upper bound on a proposed cap. It does not rule out other ways to solve them.

In unary rank the flag has one field line, so its first projected SVP is already the original full-degree homogeneous problem. Rescaling the squared metric by \(1/\mu(C)\) changes both sides of (2) by the same factor and does not repair this radius comparison. [Filtration and bounded-radius source](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean) · [Canonical inputs of large normalized minimum](../../IDEAL_CLASS_MINIMUM.md)

## The normalized dual queries retain the full lattice shape

Consider unary \(C\) at source target zero, so the first unrestricted closest point is known to be zero. Grant its squared minimum \(\mu(C)\) as additional data. Given a rational covector \(h\notin C^\#\) of exact order \(2^e\) modulo \(C^\#\), set
\[
                    S=\{z\in C:h(z)\in\mathbb Z\}.
\]
Then \(C/S\) is cyclic of order \(2^e\), and \(h\) is a valid primitive Smith character. The unary record normalization is exactly \(Q_N=Q/\mu(C)\), so its dual quadratic form is \(Q_N^\#=\mu(C)Q^\#\). At exponent zero the nearest-character-representative primitive asks for
\[
              \arg\min_{u\in C^\#}Q_N^\#(h-u)
                  =\arg\min_{u\in C^\#}Q^\#(h-u).           \tag{3}
\]
This is the original dual CVP with an unchanged minimizing set. The same statement holds for odd-order characters. A mixed-order character is split before these calls; it should not be treated as an unsplit query.

Dyadic rational centers already suffice to model general rational-target CVP. In written coordinates a rational Gram and target give an explicit positive rational mesh \(\delta\) for differences of squared distances. Approximate the target by a dyadic center at physical error \(\varepsilon<\delta/[16(1+R)]\), also taking \(\varepsilon<1/4\), where \(R\) is a rational upper bound for the original target norm. The zero lattice point bounds the distance of any new closest point by the new target norm. The change in squared distance for an old or new minimizer is then less than \(\delta/4\). No originally worse grade can become minimal. A dyadic approximation with this error has polynomial bit size, by bounds from the rational Gram. A target already in the lattice is handled by membership.

Equation (3) is a family statement about valid inputs to the nearest-representative primitive. It does not prove that a fixed implementation of Smith normal form selects a specified generator, or that every execution must invoke every target. It shows that the stated dual-query conditions, even after unary normalization and with the source minimum supplied, impose no general small-radius or lower-degree restriction on that primitive.

## Applicable positive solvers and the remaining distinction

An actual rooted graph superbase permits polynomial-time affine CVP outside one coset. A coefficient congruence described as a graph does not supply such a superbase for its physical Gram. [Graph metric solver](GRAPH_CVP_WITH_SYNDROMES.md)

The shifted real-ideal decoder applies to a real unary ideal at radius \(c\kappa\), for fixed \(c<e^{1/4}\). The avoidance construction neither turns its arbitrary complex same-field queries into such real unary instances nor proves that radius condition. [Shifted real decoder](SHIFTED_REAL_IDEAL_DECODING.md)

After eliminating the digit-floor variables of a tested scalar residue, the remaining physical query is exactly
\[
       \min_{z\in C,\ a_s(z)\equiv\kappa\pmod P}
                              Q(c_0+z-t).                   \tag{4}
\]
Here \(P\) is numerically polynomial, but the original metric and its coordinate correlations remain. The reduction prices the number and written size of these queries. A uniform bound for solving them, or an input-generated collection of affordable lower-field sections containing their optima, is still missing.

The earlier valuation-layer reduction already expresses homogeneous SVP through full-dimensional affine calls. Its fixed-class example has a cheaper homogeneous competitor, so difficulty of an individual affine call must not be confused with difficulty of selecting a minimum-bearing branch. [Valuation-layer reduction](SHORTEST_VALUATION_LAYERS.md) · [Fixed affine class and its cheaper homogeneous competitor](RAMIFIED_AFFINE_CVP_COMPLEXITY.md)

These checks used exact identities and the published radius interface, with independent review of the oracle dependencies. No new numerical controls were run. No published manuscript or cycle index was changed.
