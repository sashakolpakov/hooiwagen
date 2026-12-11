# Priced rational low-rank completion of native Hermitian moments

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This is a basic second-moment operation on a full-span marked module. It preserves the mean and every native Hermitian quadratic statistic. It does not preserve arbitrary higher moments, additional conjugate lags, dense ordinary predicates, or the objective value of an unrelated natural dual.

## 1. Actual input and output

Let \(K=\mathbb Q(\zeta_{2N})\), with \(N\ge2\) dyadic, \(F=K^+\), and \(i\in K\); put \(R=\mathbb Z[\zeta_{2N}]\). Let an attained affine source in \(K^r\) be written
\[
                     x=a+B y,\qquad y\in\mathbb Z^{Nr},
 \tag{1}
\]
where \(B\) is an invertible ordinary rational coordinate matrix. This includes every full-rank, possibly nonfree, \(R\)-module after choosing its ordinary basis. No integral free \(R\)-basis is required.

Supply a rational mean \(m\in\mathbb Q^{Nr}\) and rational covariance \(\Sigma\succeq0\). Equivalently supply positive normalized moments through degree two. Let \(m_x=a+Bm\), and acquire the field Hermitian covariance
\[
 H=\ell((x-m_x)(x-m_x)^*)\in\operatorname{Herm}_r(K).
 \tag{2}
\]
Every embedding of \(H\) is positive semidefinite, because it is obtained from the same real PSD covariance by applying the corresponding complex linear coefficient map.

There is an unconditional classical Las Vegas algorithm returning rational columns \(w_1,\ldots,w_l\in\mathbb Q^{Nr}\), where
\[
 l\le2k\le2r,\qquad k=\operatorname{rank}_K H,
 \qquad \Sigma'=\sum_{\nu=1}^l w_\nu w_\nu^{\mathsf T}\succeq0,
 \tag{3}
\]
such that the covariance \(H\) in (2) is unchanged. All returned coefficients have polynomial bit length, and the expected bit cost is polynomial in \(N,r\) and the original written source and moment lengths. A bounded clock with recognized failure has the same polynomial cost times \(\log(1/\varepsilon)\), for declared failure probability \(\varepsilon\). Every successful answer is checked by exact field and rational identities.

Keep the mean \(m\) unchanged. Then the replacement
\[
 M'_1=
 \begin{pmatrix}
 1&m^{\mathsf T}\\m&mm^{\mathsf T}+\Sigma'
 \end{pmatrix}\succeq0
 \tag{4}
\]
is an exact rational normalized positive moment matrix.

## 2. The already-priced real-dyadic four-square compiler

The operative arithmetic theorem is the published [four-square compiler audit](../original-target-2026-12-05/continuation/FOUR_SQUARE_COMPILER_AUDIT.md), SHA256 a10ee54e9c132b233d7fc681ebc9fb91bcb5d6e423fa0994441db8999084efb8. It was fully read for this composition. Chapter 34 already imports this theorem for its exact saturated coefficient-embedding predecessor.

It constructs, for every totally positive \(\alpha\in F\),
\[
             \alpha=b_0^2+b_1^2+b_2^2+b_3^2,\qquad b_j\in F,
 \tag{5}
\]
in unconditional classical expected polynomial bit time, with the field degree charged. This is stronger than merely citing existence of four squares. Here is its finite-height mechanism.

First clear a positive ordinary denominator \(c\), apply the integral algorithm to \(c^2\alpha\), and divide by \(c\). In each quadratic real-dyadic tower step \(F/F_0\), with involution \(\tau\), a nonfixed integral positive input has positive integral trace and norm
\[
             t=\alpha+\tau\alpha,\qquad v=\alpha\tau\alpha.
\]
Represent \(v=N_{\mathbb H}(Z/Q)\) recursively over \(F_0\), with \(Z\) integral and \(Q>0\) an ordinary denominator. Define
\[
 X=Q\alpha+Z,\qquad b=Q^2t+2QZ_0.
 \tag{6}
\]
Hamilton quaternion multiplication gives \(N_{\mathbb H}(X)=\alpha b\). The two conjugates of \(\alpha\) are distinct positive numbers at every real place, so \(t>2\sqrt v\); hence \(b>0\). Recursively represent \(b=N_{\mathbb H}(P/q)\). Then
\[
                         X\bar P/(qb)
 \tag{7}
\]
has norm \(\alpha\). If \(\alpha\) is fixed by the tower involution, recurse without (6).

The supplied representation is normalized after each step. For a representation \(P/D\), simultaneous rational LLL approximation finds an ordinary integer \(q>0\) and integral \(p\) with
\[
 q\le L,\qquad |\sigma(qP_j/D-p_j)|<1/8,
 \qquad
 \log L=O(d_F^2+d_F\log(d_F+1)),
 \tag{8}
\]
where \(d_F=[F:\mathbb Q]\). The integral real-cyclotomic basis has conjugates bounded by two. The explicit \((4d_F+1)\)-dimensional approximation lattice has determinant \(1/L\), so the stated LLL bound is polynomial in the written degree and bit lengths, not an enumeration up to \(L\).

If \(qP=Dp\), the ordinary denominator is already at most \(L\). Otherwise an exact reflection in the quadratic form \(\sum P_j^2-\alpha D^2\) changes the integral denominator to
\[
                    D'=D\sum_j(p_j-qP_j/D)^2.
 \tag{9}
\]
It is nonzero and satisfies \(0<|\sigma D'|<|\sigma D|/16\) at every place. Thus its positive integral absolute norm decreases geometrically. Numerator sizes are controlled by
\(|\sigma P_j|\le|\sigma D|\sqrt{\sigma\alpha}\), and the orthogonal real-cyclotomic basis converts these embedding bounds into polynomial coordinate heights. This is an effective reflection descent from the supplied representation.

The tower has logarithmic depth and at most \(2d_F-1\) nodes. Child house logarithms grow by at most a factor two plus the polynomial normalization overhead, so every intermediate and final rational coordinate has polynomial written height. The only randomized leaves are over \(\mathbb Q\), using the unconditional algorithm of [Pollack–Treviño, Section 4](https://math.colgate.edu/~integers/sjs15/sjs15.pdf). Its operations involve polynomial-bit integers and have polynomial expected count. The primary paper's introduction and bit-cost convention were directly checked; the repository separately audits its unconditional integer backend. No replay or numerical test was run here.

Exact checks certify every output. Truncating a known polynomial expected clock at twice its bound gives constant success; independent bounded repetitions give failure at most \(\varepsilon\) in \(O(\log(1/\varepsilon))\) such clocks. This does not replace a verified decomposition by an approximate one.

Pair (5) into
\[
             z_1=b_0+ib_1,\qquad z_2=b_2+ib_3,\qquad
             \alpha=z_1\bar z_1+z_2\bar z_2.
 \tag{10}
\]
Therefore two CM norms, not four, suffice at this same acquired cost.

## 3. Hermitian elimination and the actual rational covariance

Perform exact Hermitian LDL on \(H\), using one common field permutation. For a nonzero PSD Hermitian matrix, some diagonal entry is nonzero. A zero diagonal has a zero row at every embedding. Every nonzero chosen pivot is totally positive: it is nonnegative at each embedding, and a nonzero field element cannot vanish at just one embedding. Schur complements remain PSD at all places.

Thus exact elimination gives
\[
                H=\sum_{j=1}^k d_j l_jl_j^*,
       \qquad d_j\in F\ \hbox{totally positive},\quad l_j\in K^r.
 \tag{11}
\]
Field arithmetic and minor bounds give polynomial heights in the input dimensions and bits. There is no numerical decision whether a tiny pivot is zero.

Apply (10) to every \(d_j\), and put \(v_{j,t}=l_jz_{j,t}\). Then
\[
                   H=\sum_{j=1}^k\sum_{t=1}^2 v_{j,t}v_{j,t}^*.
 \tag{12}
\]
Use the actual ordinary inverse basis from (1):
\[
                   w_{j,t}=B^{-1}\operatorname{coeff}_K(v_{j,t}).
 \tag{13}
\]
These are rational vectors; they need not be integral original words. The proposed replacement is a covariance, not a list of source points. Equations (12)–(13) prove (2)–(4), with rank at most \(2k\). Exact rational nullspace and saturation algorithms acquire its kernel with polynomial output heights.

This proof uses the full ordinary span of \(B\). For a proper rational subspace of \(K^r\), the factors in (12) need not lie in that subspace and (13) may be impossible. No replacement on such a source is asserted.

## 4. Exactly which statistics are preserved

The entire mean and the field matrix \(H\) are preserved. In particular, for every written Hermitian \(A\in\operatorname{Herm}_r(K)\), scalar constant \(c\), and rational real linear functional \(L\),
\[
 \ell\!\left(c+L(x)+\operatorname{av}(x^*Ax)\right)
 =
 \ell'\!\left(c+L(x)+\operatorname{av}(x^*Ax)\right),
 \tag{14}
\]
because the quadratic covariance contribution is \(\operatorname{av}\operatorname{tr}(AH)\), and the mean contribution is unchanged. Thus every original marked Hermitian objective, including its affine shift and constant, is preserved.

For native rank one this fixes the complete field datum \(c_0=\ell((x-m_x)\overline{(x-m_x)})\) using ordinary rational covariance rank at most two. The rank-two bound is sharp: the preserved separate example \(K=\mathbb Q(\zeta_8)\), \(c_0=3+\sqrt2\), has no rational rank-one completion by the incompatible norm-valuation parities at the two primes over seven.

For consecutive conjugate lags \(c_j\), \(j>0\), this argument does not prove completion. Applying (12) to the formal vector \((x,\sigma x,\ldots)\) forgets that its physical source is the proper ordinary subspace
\[
                    \{(x,\sigma x,\ldots):x\in K\}.
 \tag{15}
\]
Arbitrary Hermitian factors need not have successive Galois-conjugate entries. Formula (13) then fails its source-span premise. Ordinary real chordal completion likewise does not establish this arithmetic condition.

No arbitrary ordinary quadratic statistic, integer-gap expectation, higher SOS moment, or natural-dual objective is claimed to be preserved. Additional requirements must be checked on the returned covariance or imposed by a separately proved construction.

## 5. A source-valid original word or cut at the replacement

Suppose the unchanged original objective \(q\ge0\) has grade spacing \(\delta\), the queried \(U\) is on that grade grid, and
\[
                         \ell(q)\le U+\delta/4.
 \tag{16}
\]
Equation (14) gives the same inequality for \(\ell'\). Its covariance rank is at most \(2r\), so the already developed low-rank original-fiber terminal applies at ordinary dimension at most \(2r\).

Briefly, take a saturated integer row basis \(T\) of the rational covariance kernel. If a component of \(Tm\) is nonintegral, its adjacent-integer gap has negative \(\ell'\)-value and is valid on every original integer word. Otherwise \(Tm=a\) is integral, and saturation gives \(T\mathbb Z^{Nr}=\mathbb Z^{Nr-k'}\). The attained fiber \(Ty=a\) has ordinary rank \(k'\le2r\). Exact CVP in the ORIGINAL metric, with the separately handled forbidden-zero and shifted-objective cases, costs \(2^{O(r)}\operatorname{poly}(N,\beta)\).

If its allowed minimum \(\mu_C\le U\), return actual original competitors. If \(\mu_C>U\), then \(\mu_C\ge U+\delta\), and
\[
 h_C=q-\mu_C+\max(1,\mu_C)\|Ty-a\|^2
 \tag{17}
\]
is valid on all allowed original words and has \(\ell'(h_C)\le-3\delta/4\). The rank-zero fiber containing only the forbidden original zero uses the usual integer residual minus one. Additional original admissibility constraints require their own constrained fiber solver; dropping only auxiliary chamber clauses is legitimate for original unconstrained minimum search.

The negative value in (17) is at the REPLACEMENT functional. It need not be negative at the supplied old functional \(\ell\), and need not increase that old natural-dual objective by a priced amount. A returned word is always checked in the original source. At \(U=\mu\) it is a first; above that grade it is a competitor. This note proves neither a bounded sequence of such replacements nor unrestricted exact minimum recovery.

## 6. Cost and scope

The supplied source is full-span, the exact moments are rational, and all field/basis data are written. The entire replacement is classical, with expected cost polynomial in \(N,r\) and the input/source/moment bit lengths; bounded recognized failure is paid as above. Its original-fiber terminal adds \(2^{O(r)}\), so it is polynomial at fixed native rank. No new canonical, unit-extraction, factoring, or prescribed-generator call is required by this construction.

The number-field arithmetic is the existing real-dyadic compiler, not a newly inferred growing-field complexity theorem for arbitrary quadratic-form algorithms. Its old finite replays are not used as proof or rerun. This note was derived and checked by static analytical work only, with no mathematical programs/tests/builds or repository/Git mutation.
