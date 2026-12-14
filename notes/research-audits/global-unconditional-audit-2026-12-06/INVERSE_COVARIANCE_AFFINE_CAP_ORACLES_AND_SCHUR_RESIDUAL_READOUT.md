# Inverse-covariance affine cap oracles and Schur residual readout

Alexander Kolpakov — Advent 2026  
Analytical note, 11 December 2026.

An acquired scalar native covariance gives an exact cap-separation test. The test uses the complete unary affine \(2g\) reader, including its actual output and error cost. It also applies after a rational Schur projection: one lists the fractional ideal closure of the actual additive image, rejects unattained labels, and solves each attained original fiber. This distinction prevents an ordinary affine fiber from being mistaken for a fractional ideal.

## 1. The operative complete-list import

Let \(K=\mathbb Q(\zeta_{2N})\), with dyadic \(N\ge2\), \(R=\mathbb Z[\zeta_{2N}]\), and
\[
 q_0(z)=N^{-1}\operatorname{Tr}_{K/\mathbb Q}(z\bar z).
\tag{1}
\]
The power basis of \(R\) is orthonormal for \(q_0\), so \(g_0(J)=\operatorname{covol}_{q_0}(J)^{2/N}=|\operatorname{Nm}(J)|^{2/N}\) for every fractional ideal \(J\). For a totally positive \(\omega\in K^+\), put
\[
 q_\omega(z)=\operatorname{av}(\omega z\bar z),\qquad
 g_\omega(J)=g_0(J)\operatorname{GM}(\omega).
\tag{2}
\]
Here \(\operatorname{av}=N^{-1}\operatorname{Tr}\), and the geometric mean counts all \(N\) embeddings.

We use the public theorem [Affine and projective balls from skipped Frobenius steps](../dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md), SHA256 `d76be55f4f8cdea8191195db254f25ff481e0cd9e274bef0ae8d4fb2e70fdd55`. Its opening theorem and first item under “The three radii” list the complete unary affine ball at any rational target through every written rational squared radius at most \(2g_\omega(J)\). The bounded-error quantum cost is
\[
       2^{O(\log^2(2N))}\operatorname{poly}(\beta),
\tag{3}
\]
with a fixed original-height exponent, and includes every output and false candidate. The metric and target may have binary-large height. Repetitions and all calls are charged to the chosen completeness-confidence budget. An empty returned list is used below only on this charged completeness event; exact membership checks alone do not certify completeness.

This is the same affine-list contract used by the published [Schur-reduction](SCHUR_REDUCTION_OF_JOINT_MEAN_METRICS_TO_ORIGINAL_AFFINE_READOUT.md) and [original-fiber](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md) notes. The new operation here acquires the metric from the actual query covariance and uses complete failure as a cap-valid separator.

## 2. A rational scalar feature and its actual arithmetic image

The original affine source is written in its actual integral coordinates \(y\in\mathbb Z^d\). Its original positive rational quadratic objective is \(q(y)\), and at most one specified original word is forbidden. Fix a rational cap \(U\). All membership, objective and forbidden-word tests below refer to this original source. Auxiliary chamber clauses are not used to reject a word in a global cap search.

Choose a written rational linear map
\[
            L:\mathbb Q^d\longrightarrow K,\qquad
            \kappa=\dim_{\mathbb Q}\ker L.
\tag{4}
\]
Define the actual additive image and its fractional ideal closure by
\[
           A=L\mathbb Z^d,\qquad J=R A.
\tag{5}
\]
When \(L\ne0\), \(J\) is a nonzero full fractional ideal, even if \(A\) has ordinary rank less than \(N\). Compute \(A\) from the original image columns and \(J\) from their \(R\)-rotations using exact rational HNF. Both have polynomial written height. We do not identify \(A\) with \(J\).

For any field label \(z\), exact linear algebra and Smith/Hermite form decide \(z\in A\), and, if it is attained, supply the original affine fiber
\[
                  \{y\in\mathbb Z^d:Ly=z\}.
\tag{6}
\]
It has ordinary rank \(\kappa\). The existing exact original-fiber reader finds every nearest original word on it, handles a forbidden word and all ties, and costs \(2^{O(\kappa)}\) times a fixed polynomial in its written input. A singleton fiber is checked directly. If a forbidden point is the unique nearest point, the nonzero-coset modulo twice the difference lattice procedure supplies the nearest allowed points with the same \(2^{O(\kappa)}\) bound. In particular the reader decides whether the fiber contains an allowed original word through \(U\). This is the published [original-fiber contract](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md), used here as an operative import. The operation never substitutes ideal membership for attained-label membership.

## 3. The acquired covariance and the exact passing test

Let the original query have rational mean \(m\) and rational PSD covariance \(\Sigma\). Form the exact field element
\[
 c=\ell\bigl((L(y-m))\overline{L(y-m)}\bigr)
   =\sum_{a,b}\Sigma_{ab}L(e_a)\overline{L(e_b)}\in K^+.
\tag{7}
\]
If \(c\ne0\), it is totally positive. Indeed, rational LDL expresses (7) as a sum of positive rational multiples of field norms. At least one field factor is nonzero, and a nonzero field element is nonzero at every embedding.

The test is
\[
                     \operatorname{GM}(c)<2g_0(J).
\tag{8}
\]
It is exact rational arithmetic after taking the \(N\)-th power:
\[
                  \operatorname{Nm}_{K/\mathbb Q}(c)
                      <2^N|\operatorname{Nm}(J)|^2.
\tag{9}
\]
No algebraic comparison of separately chosen embedding radii is required.

Choose the actual scalar metric
\[
                              \omega=c^{-1}.
\tag{10}
\]
Its centered energy at the OLD query is exactly
\[
                 \ell\bigl(q_\omega(L(y-m))\bigr)=1,
 \qquad g_\omega(J)=\frac{g_0(J)}{\operatorname{GM}(c)}.
\tag{11}
\]
To choose a strict rational radius with a fully written margin, put
\[
 A_* =\frac{2^N|\operatorname{Nm}(J)|^2}{\operatorname{Nm}(c)}>1,
 \quad
 \eta=\min\left\{\frac12,\frac{A_*-1}{N2^N}\right\},
 \quad \mathcal R=1+\eta.
\tag{12}
\]
Since \(1\le1+\eta\le2\), the mean value theorem gives
\[
        (1+\eta)^N\le1+N2^{N-1}\eta
                         \le1+(A_*-1)/2<A_*.
\tag{13}
\]
Thus \(1<\mathcal R<2g_\omega(J)\). The bit lengths of \(A_*\), \(\eta\), \(\mathcal R\) and \(\omega\) are polynomial in the original written query, map and source data. A very small strict margin costs precision bits, not a numerical search through its reciprocal.

## 4. Original word or genuine old-query cap separator

Invoke the complete affine reader on \(J\), target \(Lm\), metric \(\omega\), and squared radius \(\mathcal R\). For each returned label, first check \(z\in A\). For each attained label run the exact original reader on (6). If any fiber contains an allowed original word through \(U\), return such a word with its exact original verification.

If every attained listed fiber has complete NO through \(U\), then, on the affine-list completeness event, every allowed original word \(y\) through \(U\) obeys
\[
                         q_\omega(L(y-m))>\mathcal R.
\tag{14}
\]
Consequently
\[
                h(y)=q_\omega(L(y-m))-\mathcal R
\tag{15}
\]
is a rational quadratic cap-valid separator, and its OLD-query expectation is
\[
                              \ell(h)=-\eta<0.
\tag{16}
\]
The assertion is about the original query, not a replacement covariance. Every ideal-closure false label, unattained label and original-fiber failure is paid. If a returned original word leaves the auxiliary chamber, it remains a valid global original output.

The procedure is a cap oracle. A word through \(U\) is an original competitor; it is a first when \(U\) is the first original grade. A NO separator is valid through the present cap and all smaller caps. It cannot be reused at a larger cap without a new validity proof or complete NO call. Failure of (8) is an unresolved measured branch, not a statement that the original cap is empty.

## 5. The zero-covariance case

Suppose \(c=0\). Positivity in (7) implies \(L\Sigma L^{\mathsf T}=0\) in ordinary coordinates. Compute a primitive integral row basis \(T\) for the rational row space of the ordinary coefficient matrix of \(L\); then \(T\mathbb Z^d\) is the full integer target of \(T\), \(\ker T=\ker L\), and \(T\Sigma T^{\mathsf T}=0\).

If some entry \(tm\) of \(Tm\) is nonintegral, the original integer-gap polynomial
\[
          (ty-a)(ty-a-1),\qquad a=\lfloor tm\rfloor,
\tag{17}
\]
has strictly negative OLD-query expectation and is valid on every original integer word. If all entries are integral, the fiber \(Ty=Tm\) is attained. Run its exact rank-\(\kappa\) original reader. A complete NO through \(U\) gives the cap-valid separator
\[
                             \|Ty-Tm\|^2-1,
\tag{18}
\]
whose old expectation is \(-1\). If the fiber is a single forbidden word, the same cap-valid statement holds on allowed original words. If \(L=0\), the only fiber is the whole original source and its dimension is charged; no rank saving is claimed.

For the unprojected unary chart \(L=B\), zero covariance means \(\Sigma=0\). If the mean is an allowed original integer word and \(\ell(q)\le U+\delta/4\), where the original energies and \(U\) lie in \(\delta\mathbb Z\), it has energy at most \(U\). Otherwise use (17), or test the singleton and use (18) after a complete NO through the original cap. This includes both a forbidden singleton and an allowed singleton above the cap; zero is not assumed to be allowed.

## 6. Optimality among all scalar native metrics

For the fixed feature map \(L\), ideal closure \(J\), and positive covariance \(c\), any totally positive scalar metric \(e\) has old centered energy \(E_e=\operatorname{av}(e c)\). Arithmetic–geometric mean gives
\[
       \frac{E_e}{g_e(J)}
       =\frac{\operatorname{av}(e c)}{g_0(J)\operatorname{GM}(e)}
       \ge\frac{\operatorname{GM}(c)}{g_0(J)}.
\tag{19}
\]
Equality holds for \(e=c^{-1}\), up to a positive rational scalar. Thus (8) is precisely the strict passing condition for this factory: a scalar invariant affine ball can have radius larger than its old expected centered energy and still fit within its \(2g\) guarantee if and only if (8) holds. A target different from \(Lm\) adds a nonnegative squared distance to the old expected energy and does not improve this ratio.

**The optimal invariant metric in every fixed native rank.** On the full original module let \(J\) be the finite-order mark, \(m\) the query mean and \(\bar C\) the average of the centered covariance under its rotations. For every invariant positive Gram \(A\), the centered price is \(\operatorname{tr}(A\bar C)\), and shifting the center from \(m\) adds its squared displacement. If \(\bar C>0\), compute the canonical filtration in \(H=\bar C^{-1}\), with ordinary dimensions \(d_i\) and increasing squared determinant slopes \(s_i\). The infimum of the price divided by the least squared slope \(s_1(L,A)\), over all centers and invariant metrics, is \(\Theta=\sum_i d_i/s_i\).

Indeed, normalize \(s_1(L,A)=1\). In \(H\)-orthonormal coordinates let \(u_i\) be the geometric mean of the eigenvalues of the successive Schur complements of \(A\) on the filtration. Every prefix has squared covolume at least one, so \(\sum_{i\le j}d_i\log(s_i u_i)\ge0\). Schur complementation and AM–GM bound the trace below by \(\sum_i d_i u_i\). Using \(s_i u_i\ge1+\log(s_i u_i)\) and summing by parts against decreasing \(1/s_i\) gives the claimed lower bound. Scale the orthogonal graded blocks of \(H\) by \(1/s_i\). Each graded lattice is semistable of scale one. Successive integral projections of any sublattice have covolumes at least one and the full lattice has covolume one, so this metric attains equality.

Dyadic scales in \([1/s_i,2/s_i]\) give a rational \(A\) of least slope at least one and price \(v\le2\Theta\). At fixed budget \(v\), list the closed affine ball about \(m\) of squared radius \(v+1\). Test its original words through the trial grade. A complete miss certifies the strict original-cap cut \((z-m)^{\mathsf T}A(z-m)\ge v+1\) at this query. For singular \(\bar C\), compute the actual integral slice \(m+\operatorname{im}\bar C\) by HNF. Cleared integral equations \(Dz=b\) have zero residual price. An empty slice gives \(\|Dz-b\|^2\ge1\). Otherwise translate by an attained point and work in the smaller module, testing the singleton directly at rank zero. Lift a slice cut by rational affine retraction and add a multiple of \(\|Dz-b\|^2\) bounding its negative part on the original cap box. At fixed rank and radius the complete-list and filtration costs are quasipolynomial with a fixed input-bit exponent. For a uniform signed rotation orbit of an actual unary first \(x\), the optimized price is \([I:Rx]^{2/n}\), which can grow linearly in \(n\). [High-minimum ideal classes](../dyadic-single-row/AFFORDABLE_PROFILE_DENOMINATOR_AT_FULL_SCALE.md)

## 7. Few pinned readings and the actual Schur residual

Specialize to a full unary source \(x=a_0+B y\), \(y\in\mathbb Z^N\), where the columns of \(B\) are the actual basis of a fractional ideal \(I\). Let \(f\) have \(k\) pinned ordinary rows. Select \(f_0\) spanning its covariance-reading space, and put
\[
 P=f_0\Sigma f_0^{\mathsf T},\quad
 C=\Sigma f_0^{\mathsf T},\quad
 \Pi=C P^{-1} f_0,\quad
 S=C P^{-1}C^{\mathsf T},\quad
 \Sigma_0=\Sigma-S.
\tag{20}
\]
If \(P\) is empty, put \(\Pi=S=0\). Otherwise \(P\succ0\), \(f_0C=P\), and
\[
 \Pi^2=\Pi,\quad \operatorname{im}\Pi=\operatorname{im}C,
 \quad \Pi\Sigma\Pi^{\mathsf T}=S,
 \quad (I-\Pi)\Sigma(I-\Pi)^{\mathsf T}=\Sigma_0\succeq0.
\tag{21}
\]
Use the rational scalar feature
\[
                    L=B(I-\Pi).
\tag{22}
\]
Its kernel is the peeled space, of ordinary dimension
\[
                 \kappa=\operatorname{rank}(f\Sigma f^{\mathsf T})\le k.
\tag{23}
\]
Compute the actual image \(A=L\mathbb Z^N\), its ideal closure \(J=RA\), and the residual native scalar
\[
                        c_0=\mathcal H_B(\Sigma_0).
\tag{24}
\]
Here \(\mathcal H_B(\Xi)=\sum_{a,b}\Xi_{ab}(Be_a)\overline{Be_b}\).
These are exactly the objects (5) and (7) for this map. Therefore the single exact condition
\[
                       \operatorname{GM}(c_0)<2g_0(J)
\tag{25}
\]
gives an original word or an old-query separator with no further coordinate pin. The list uses native rank one, and every original inverse fiber has ordinary rank at most \(k\). The large variance already peeled into \(S\) does not enter (25).

No invariance of the ordinary kernel under multiplication by \(i\) is required here: \(L\) is allowed to be rational-linear rather than \(K\)-linear. The ideal closure is used only for a complete containing list. Its extra elements are tested against the actual additive image before original inversion. In particular, an ordinary fiber of rank \(\kappa<N\) is never assigned a fractional-ideal determinant or fed directly to the unary ideal reader.

The projection can introduce binary-large denominators, and the ideal closure can enlarge the actual image substantially. Both effects are included in the exact \(J\) and in its measured scale. There is no assertion that Schur projection always improves (8). For an empty pin set, (22) is the original unary chart and \(J=I\), recovering the unprojected test. For a proper ordinary source, the general statement in Sections 2–5 applies to its actual written \(L\); the full-span formula (22) is not silently substituted for its chart.

## 8. Total clock and confidence

The exact feature, field covariance, reciprocal, rational margin, additive image, ideal closure, norm comparison and every fiber description have polynomial written height in \(N,d\) and the original input/query bits. The complete affine list has the fixed-native-rank-one quantum cost (3). Each attained label costs \(2^{O(\kappa)}\) times a fixed polynomial for the original fiber. Thus a finite bank of \(M\) written maps has total cost
\[
  M\,2^{O(\log^2(2N))}\,2^{O(\kappa_{\max})}
      \operatorname{poly}(N,d,\beta,\log(1/\varepsilon)),
\tag{26}
\]
with the number and height of all candidate maps charged. This is quasipolynomial when the bank is quasipolynomial and \(\kappa_{\max}=O(\log^2(2N))\). No exponent on the original bit size grows with \(\kappa\).

Allocate the total completeness error across every bounded map trial and every outer cap-oracle call before using a NO cut. For a known bound \(Q_{\max}\) on calls, assign at most \(\varepsilon/Q_{\max}\) to each call. Alternatively, call \(j\) can receive \(\varepsilon/[j(j+1)]\); the sum is at most \(\varepsilon\), and its amplification costs only the additional \(O(\log j+\log(1/\varepsilon))\) repetition factor. The total clock still charges a stated bound on the number of calls; a summable error schedule does not itself bound that number. On the joint complete-list event all separators returned above are valid. Exact checks certify every returned original word independently of that event, but do not certify that no label was omitted. The process neither infers a universal passing map nor bounds the number of pins or outer refinements. It supplies a fully acquired native scalar test, a complete original inverse, and a separator at the actual old query whenever that test passes.
