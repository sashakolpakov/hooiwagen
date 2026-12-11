# Actual projection fibers, value grids, and native aggregation

Alexander Kolpakov — Advent 2026

Analytical research audit, 11 December 2026. This records the exact lift operation missing from a real small-projection certificate, one affordable arithmetic strengthening, and the cost of a literal native quotient aggregation. It does not turn a conditional tensor-search promise into a universal exact algorithm.

## 1. The attained projection and its integral lift defect

Use an actual ordinary basis of an original lattice, so its coordinates are \(x\in\mathbb Z^D\), with \(q(x)=x^{\mathsf T}Gx\) for rational positive definite \(G\). Let \(C\) be an integral reading matrix of rank \(k\). Its attained image is \(A=C\mathbb Z^D\), not the entire ambient integer space. Integer normal forms acquire \(A\), its membership test, one lift \(z_y\in\mathbb Z^D\) for every attained \(y\), and a basis matrix \(K\) for the saturated kernel.

Keep independent rows \(C_0\), and check all other equations for consistency. The unique real minimizing lift and its cost are
\[
 x_y^{\rm re}=G^{-1}C_0^{\mathsf T}(C_0G^{-1}C_0^{\mathsf T})^{-1}y_0,
 \qquad m(y)=y_0^{\mathsf T}(C_0G^{-1}C_0^{\mathsf T})^{-1}y_0.
 \tag{1}
\]
They are rational and have polynomial written height. At \(k=0\), the only attained label is zero and we set \(x_y^{\rm re}=0\), \(m(y)=0\). Put \(t_y=x_y^{\rm re}-z_y\in\ker C\). Orthogonality gives the exact identity
\[
 \min_{x\in\mathbb Z^D,\ Cx=y}q(x)
 =m(y)+\min_{u\in\mathbb Z^{D-k}}q(Ku-t_y).
 \tag{2}
\]
The second term is an ordinary affine closest-vector problem in the actual kernel lattice. Changing the HNF lift translates its target by a kernel word and changes neither term. At \(y=0\) the unrestricted minimum is zero; an original SVP search must exclude zero separately. At kernel rank zero there is one candidate, tested directly.

Thus the multichart test's attained labels and real minima are genuine acquired data, but a small \(m(y)\) does not supply a cheap integral lift. Formula (2), rather than image membership alone, is the exact remaining quantity. The general ordinary exact solver pays \(2^{O(D-k)}\) times polynomial written height for a nonzero-dimensional fiber, with the appropriate zero exclusion. No numerical height scan is implicit.

## 2. An affordable exact grid strengthening

For one attained fiber write
\[
 q(z_y+Ku)=a_y+2b_y^{\mathsf T}u+u^{\mathsf T}G_Ku,
 \qquad G_K=K^{\mathsf T}GK.
 \tag{3}
\]
If the kernel is nonzero, acquire
\[
 h_y=\gcd_{\mathbb Q}\bigl(
 \{2b_{y,i}+(G_K)_{ii}\}_i,
 \{2(G_K)_{ii}\}_i,
 \{2(G_K)_{ij}:i<j\}\bigr)>0.
 \tag{4}
\]
The binomial expansion in the integer variables \(u_i\) proves that every fiber value lies in \(a_y+h_y\mathbb Z\). Conversely, first and second finite differences show that this is exactly the affine additive value grid. This does not say that every grid level is represented. A common denominator and integer gcd acquire it in polynomial bit cost.

The strengthened lower bound is the single rational ceiling
\[
 e(y)=a_y+h_y\left\lceil\frac{m(y)-a_y}{h_y}\right\rceil,
 \qquad m(y)\le e(y)<m(y)+h_y.
 \tag{5}
\]
In the source's multichart certificate enumerate the same tuples of minors, optional guard readings, attained bounded labels, and nonzero-minor tests. Replace the real lower bound by (5). If every simultaneous nonzero-minor label has \(e(y)\ge B\), the incumbent of grade \(B\) is certified shortest after the complete searches of the individual tensor charts. Indeed a strictly cheaper first would lie outside all searched chart varieties only if one such tuple and label had a fiber value below \(B\), contrary to (5). For closed coverage through \(B\), use \(e(y)>B\). Zero-dimensional fibers are checked as actual words instead.

If the number of stacked rows is \(O(\log D)\), their through-incumbent integer bounds are polynomial, and the number of chart tuples has the stated strict quasipolynomial bound, the new test retains that clock. It adds polynomial rational arithmetic for every already counted label. It uses neither a factorization nor a kernel CVP call. This is an application of the existing actual-source value-grid construction, not a new integer-valued-polynomial acquisition theorem.

## 3. Why these grids need not remove the projection obstruction

Suppose now that the original bilinear lattice is integral and unimodular, and \(D>2k\). The kernel \(K_C=L\cap\ker C\) is primitive of rank \(D-k\). On any attained fiber \(z+K_C\), let \(h\) be the positive integer gcd of \(q(z+u)-q(z)\), for \(u\in K_C\). Then
\[
                         h\in\{1,2\}.
 \tag{6}
\]
To prove this, second differences show that \(h\) divides \(2\langle u,v\rangle\) for every \(u,v\in K_C\). If an odd prime divided \(h\), the reduction of \(K_C\) would be bilinearly totally isotropic in the nondegenerate reduction of \(L\). The same conclusion holds modulo two if \(4\mid h\). Primitivity gives reduction dimension \(D-k>D/2\) in either case. This is impossible because an isotropic space lies in its orthogonal complement. Therefore no odd prime and no second factor of two divide \(h\). This proof applies to every lift, and needs no local representation theorem.

For clarity, the accompanying real-projection witness has the following full form. Set \(\delta=\lambda_1(L^\#)\). For the orthogonal projection \(M\) of \(L\) onto the \(k\)-dimensional reading space, \(M^\#=L^\#\cap\operatorname{span}_{\mathbb R}M\). The Euclidean transference inequality gives \(k\) independent attained projection vectors of length at most \(k/\delta\). Any nonzero polynomial of degree at most \(d\) on this space is nonzero at an integer simplex point formed from these vectors with nonnegative coefficients summing to at most \(d\): the degree-\(d\) integer simplex is unisolvent. Hence one attained label with nonzero polynomial value has
\[
                              m(y)\le (dk/\delta)^2.
 \tag{7}
\]
For \(h_0\) charts, choose a nonzero minor polynomial from each and multiply them. The product is nonzero on the original real space whenever every chosen factor is nonzero there; its degree is \(3h_0\). Use its stacked reading space, including any guards, in (7). A homogeneous product vanishes at zero, so the resulting nonzero-product label is nonzero. If its real cost lies below the original incumbent \(U\), every certified reading bound through \(U\) holds on its real minimizing lift too; the label is therefore present in the enumerated box.

Combining (5)--(7), the grid-strengthened certificate necessarily has a surviving simultaneous-nonzero-minor label whenever
\[
                    B>(3h_0k/\delta)^2+2,\qquad B\le U.
 \tag{8}
\]
On a self-dual source with first grade \(\mu\), \(\delta^2=\mu\), so this applies at \(B=\mu\) if \(\mu>(3h_0k)^2/\mu+2\). The exact lift of the label can still cost at least \(\mu\). This is a limitation of these acquired lower bounds, not a failure of an exact fiber solver or a universal algorithmic lower bound. [The companion projection note](ATTAINED_PROJECTION_LABELS_AND_THE_LIMIT_OF_SMALL_GRAM_CERTIFICATES.md) gives the full projection witness and grid-content argument, also reproduced above.

## 4. The ordinary kernel is usually not a native kernel

Let the original module have native rank \(r\) over \(F=\mathbb Q(\zeta_{2N})\), with dyadic \(N\ge2\), integer ring \(R\), and \(D=rN\). Write \(q_0(x)=N^{-1}\operatorname{Tr}_{F/\mathbb Q}(x\bar x)\). Every rational ordinary row has a unique expression
\[
 \ell_j(x)=N^{-1}\operatorname{Tr}_{F/\mathbb Q}(a_jx),
 \qquad a_j\in\operatorname{Hom}_F(FP,F).
 \tag{9}
\]
The largest \(F\)-linear subspace contained in the ordinary kernel is
\[
 W_C=\bigcap_j\ker_F a_j
     =\ker_{\mathbb Q}\begin{pmatrix}C\\ CJ\\ \vdots\\ CJ^{N-1}\end{pmatrix},
 \tag{10}
\]
where \(J\) is the original mark. If a field subspace lies in \(\ker\ell_j\), apply \(\ell_j\) to all field multiples of each vector and use nondegeneracy of the trace pairing; this forces \(a_jx=0\). This proves maximality. All matrices, saturations and ranks are acquired by exact rational linear algebra.

For a unary source and any nonzero row, \(W_C=0\). The ordinary fiber can nevertheless have rank \(N-1\). Closing a small set of ordinary readings under the mark therefore does not preserve its small dimension. More generally its native codimension is the \(F\)-rank of the rows \(a_j\), and its ordinary codimension is \(N\) times that rank. The fixed-native-rank affine-ball theorem applies to actual native lattices and their native orthogonal quotients; it does not by itself solve the ordinary kernel in (2).

One may quotient by the acquired \(P\cap W_C\). The residual quotient still has the original ordinary equations \(Cx=y\); it does not become one named quotient label. A complete native quotient list through a passing least-slope radius can be filtered by those equations and then lifted, with every label and residual call paid. This is sound, but no new radius inequality follows from (10).

## 5. Literal aggregation of native quotient labels

There is an exact aggregation that avoids listing a full physical ball, but its finite group must be priced. Fix a rational native subspace \(W\), for example a canonical prefix, and put
\[
 P_1=L\cap W,\qquad P_2=L\cap W^\perp,\qquad
 L_0=P_1\oplus P_2,\qquad H=L/L_0.
 \tag{11}
\]
The complement is native because the original metric is invariant. The group \(H\) is finite and is acquired exactly by HNF/Smith operations. For each class choose an actual lift \(v_h\in L\) and its orthogonal parts \(a_h,b_h\). For any rational target \(z=z_1+z_2\),
\[
 \min_{x\in v_h+L_0}q(x-z)
 =\operatorname{dist}(z_1-a_h,P_1)^2
  +\operatorname{dist}(z_2-b_h,P_2)^2.
 \tag{12}
\]
Thus \(|H|\) pairs of exact affine closest-vector computations suffice to find one global closest point. For homogeneous SVP, every nonzero class is treated by (12) at zero, while the zero class uses the smaller of the two nonzero component minima. This handles the forbidden original zero. If complete ties are requested their actual output size is additionally paid. This statement concerns the original lattice and objective; an additional nonlinear restriction requires its own inverse and cannot be discarded during the separable minimization.

For a bounded cap, a component call can use the complete fixed-multiple theorem only at its admissible radius. A nonempty component list identifies its exact closest distance; an empty list supplies only the corresponding radius lower bound. A class can be discarded when the sum of proved lower bounds exceeds the incumbent. A class with an unresolved component and an insufficient lower bound remains unresolved. This gives a precise branch-and-bound implementation but not a guarantee that all relevant classes terminate within the available radii.

The literal group size is not bounded by a fixed polynomial in binary input height, even for canonical prefixes at native rank two. For integer \(H_0\ge2\), take
\[
 L=R^2,\qquad
 q(x,y)=q_0(x+y/H_0)+4q_0(y),\qquad W=F(1,0).
 \tag{13}
\]
The actual kernel \(P_1=R(1,0)\) and orthogonal quotient \(R\) have squared slopes one and four, respectively; they are unary semistable blocks, so this is the canonical two-step filtration. The perpendicular source is \(P_2=R(-1,H_0)\). Consequently
\[
                          |L/(P_1\oplus P_2)|=H_0^N.
 \tag{14}
\]
All of this is written with \(O(N^2\log H_0)\) ordinary Gram bits. Its original firsts are easy: a nonzero \(y\) costs at least four, while \(y=0\) gives the signed lower axes of grade one. Thus (14) is not a hard-family claim. It proves that enumerating this entire aggregation group is not itself an acceptable replacement for a priced cap search. A smaller representation of the attained residual-cost function, or a bound on the relevant represented classes, would be an additional constructive input.

The tied-glue predecessor demonstrates that special residual functions can indeed be processed without enumerating all tied quotient words. That positive example must retain its explicit structure. Neither (11) nor least-slope recursion supplies such a representation for arbitrary original modules.

## 6. A precise oracle sufficient for a universal first search

The missing ordinary-fiber operation can be stated without giving it a shortest word. Acquire a verified square rationally independent bank of integral ordinary rows \(s_1,\ldots,s_D\), an original incumbent \(U\), and a polynomial integer \(Q\), with
\[
                         U\,s_jG^{-1}s_j^{\mathsf T}\le Q^2.
 \tag{15}
\]
Suppose an algorithm, for any one of these rows, nonzero integer \(a\) with \(|a|\le Q\), and queried \(B\le U\), completely decides and returns a word for
\[
                 \{x\in L:s_jx=a,\ q(x)\le B\}.
 \tag{16}
\]
Then \(2DQ\) such calls decide whether the original nonzero ball through \(B\) is empty. Every nonzero word has a nonzero reading in an independent square bank, and every word through \(U\) respects (15). Conversely a returned word with \(a\ne0\) is nonzero. Clearing the original rational Gram denominator and bisecting its written grade interval therefore returns an exact original first, with only polynomially many additional calls and fixed original-height overhead. Error probabilities are allocated over the complete call bound; a NO requires the oracle's completeness guarantee.

This is a reduction identifying an exact sufficient operation. It is not a claim that the currently available native affine solver implements (16). In unary rank, (10) displays the distinction even for one row. Sampling approximate residuals or verifying candidates alone does not provide the complete NO required in this reduction.

## 7. Sources, clocks and conclusion of this audit

The full public multichart source is [CERTIFYING_TENSOR_SEARCH_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md](../dyadic-single-row/CERTIFYING_TENSOR_SEARCH_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md), reviewed SHA256 `cced1463cab9dc9ad7ee86f9bcb34a04935bf63aa099b27c8f34ed4e2d00d831`. Its attained-image consistency and union logic are preserved. The companion [OPTIMIZING_ON_ALL_TWO_DIMENSIONAL_FLATTENINGS_OF_AN_ORIGINAL_WORD.md](../dyadic-single-row/OPTIMIZING_ON_ALL_TWO_DIMENSIONAL_FLATTENINGS_OF_AN_ORIGINAL_WORD.md) and [ACQUIRING_DIGIT_TREES_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md](../dyadic-single-row/ACQUIRING_DIGIT_TREES_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md) were read in full; the latter already uses priced auxiliary integer readings to strengthen a real projection test on recognized families.

The affine value-grid construction is [ACTUAL_SOURCE_VALUE_GRIDS_AND_INVERSE_COVARIANCE_CAP_TESTS.md](ACTUAL_SOURCE_VALUE_GRIDS_AND_INVERSE_COVARIANCE_CAP_TESTS.md), read in full. The ordinary transference inequality in (7), and the paid score-bank contract in (15), are the ones recorded in [TIGHT_ORBIT_READINGS.md](../../TIGHT_ORBIT_READINGS.md). The fixed-native-rank list import is [COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md](../dyadic-single-row/COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md), reviewed SHA256 `3e4240641c8825d328ebef45e2d795aaf2101a0c14e659d3a71edaa6ddee7b08`. Chapter 47 Sections 19H--19I were fully read at manuscript SHA256 `a9673e342f9e6b0a4f18e5e5ea0fd8be7d0265c0945e3766dc383cbf17ebd1ab`. Their Gaussian lifts and widening windows prove approximation beyond the exact cutoff; they do not supply the missing complete ordinary-fiber inverse. The tied-glue source [EXACT_AFFINE_LIFTS_ACROSS_EXPONENTIALLY_MANY_TIED_QUOTIENT_LABELS.md](../dyadic-single-row/EXACT_AFFINE_LIFTS_ACROSS_EXPONENTIALLY_MANY_TIED_QUOTIENT_LABELS.md), reviewed SHA256 `40f9314b411d337640e0488bfa34fb77ab3255e96be52f7c1a6237f7800dcdec`, is a positive structured aggregation antecedent.

All exact linear algebra, saturation, quadratic contents and floors above have polynomial cost in their written rational inputs. The label enumeration retains the public certifier's bound; a general fiber costs its actual ordinary dimension, and literal native aggregation costs its actual group size and component calls. Complete affine lists retain their quantum completeness errors. No arbitrary original first, occupied label, principal generator, or unpriced numerical denominator enumeration is supplied.

The audit yields an acquired grid improvement and exact residual/aggregation contracts. It does not establish universal first coverage or a bounded number of resolving refinements. All proof work was analytical and static; no mathematical programs, numerical experiments, tests or builds were run.

## Review record

The reviewed analytical snapshot has SHA256 `70be7dbeea6d602272d65e6da486401949127e29ada04f70c6584138bd6c824a`. This copy adds publication formatting and local source links without changing the mathematical statements or proofs.
