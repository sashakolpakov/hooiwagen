# Read a native vector from a cubic contraction of the fourth tensor

Let \(L\) have its original positive definite metric \(q\) and integral isometry \(J\), with \(J^n=-I\) for dyadic \(n\) and the \(X^n+1\) action. Let \(f\ne0\) be a genuine word in the chart at fixed energy \(e=q(f)>0\). Write \(f_j=J^j f\) for \(0\le j<n\), and let
\[
                         T=\sum_{j=0}^{n-1}f_j^{\otimes4}.
\]
All calculations apply in the original integral basis or in a verified integral calibration of it. Let \(\ell\) be any written covector integral on \(L\).

## One derived vector obeys the original lattice check

Define the rotation-invariant readings
\[
 \begin{aligned}
 \Delta_\ell&=\sum_{j=0}^{n-1}
                  \big(\ell(f_j)^4-\ell(f_j)^2\big),\\
 D_\ell&=\sum_{j=0}^{n-1}
                  \frac{\ell(f_j)^3-\ell(f_j)}{6}\, f_j .
 \end{aligned}                                                    \tag{1}
\]
The cubic numerator is divisible by six at every integer. In particular \(D_\ell\in L\), with the original metric and membership. This fact can be used before any \(f_j\) is known. The summands are unchanged under replacing \(f_j\) by its negative. Replacing \(f\) by any signed rotation also leaves (1) unchanged.

Both readings are **linear functions of the unknown fourth tensor at fixed energy**. Contraction on two slots with the original Gram of \(q\) replaces those two slots by \(e\). The remaining degree-two terms in (1) follow after dividing by \(e\). For example, in the coefficient metric with \(\ell(x)=x_0\), extend subscripts negacyclically and write
\[
 C_d=\sum_j f_j^{\mathrm{coef}} f_{j+d}^{\mathrm{coef}},\qquad
 (D_\ell)_d=\frac16\left(T_{0,0,0,d}-\frac1e\sum_t T_{0,d,t,t}\right).
\]
Here the subscript \(f_j^{\mathrm{coef}}\) is an ordinary coefficient of \(f\). Thus \(\sum_t T_{0,d,t,t}=eC_d\), and more generally \(\sum_t T_{0,k,t,t+d}=C_k C_d\). In particular the latter contraction is an integral rank-one lag-product matrix. It yields additional consistency and interval tests on a proposed fourth tensor.

One can measure the linear functionals using positive quadratic forms on the ordered quadratic feature, then polarize. For example for rows \(\ell,v\), put \(A=\ell\otimes\ell\), \(B=\ell\otimes v\). Then \(T_{\ell,\ell,\ell,v}\) is one quarter of the difference of the two probes at \(A+B\) and \(A-B\). Existing one-sided quartic-mask price bounds can therefore be used without an exact reconstruction of every entry of \(T\). Each error interval is propagated with its actual rational coefficients before rounding the final integral entry of \(D_\ell\).

## Exact readout and exclusion

Each integer \(r\) satisfies
\[
    r^4-r^2\ge12\left|\frac{r^3-r}{6}\right|.
\]
Indeed it is zero when \(|r|\le1\), and the ratio on the remaining integers is \(6|r|\). Write
\[
               U(X)=\sum_j\frac{\ell(f_j)^3-\ell(f_j)}6X^j .
\]
Consequently \(\|U\|_1\le \Delta_\ell/12\) and \(D_\ell=U(J)f\). If \(\Delta_\ell>0\), then \(U\ne0\). Since its degree is below \(n\), it is a nonzero field element and its action is invertible over \(\mathbb Q\).

If \(D_\ell\) is known and \(0<\Delta_\ell\le12k\), enumerate all integral \(U\) with \(\ell_1\)-norm at most \(k\). There are at most \(2^k\binom{n+k}{k}\) candidates. Invert each nonzero action and check the returned word in the original lattice, its exact energy, and any required chart. This is quasipolynomial when \(k\) is polylogarithmic and the other prices are affordable. The reconstruction does not need the rest of the fourth tensor. If \(\Delta_\ell=12\), then exactly one \(\ell(f_j)\) is \(2\) or \(-2\), with every other reading in \(\{-1,0,1\}\). In this case \(D_\ell\) itself is a signed rotation of the desired word, selected in its unique orientation with \(\ell(D_\ell)=2\).

There is also a strict-cut option. If \(D_\ell=0\), invertibility of every nonzero \(U(J)\) forces \(U=0\), hence
\[
                       -1\le\ell(J^j f)\le1\qquad(0\le j<n).        \tag{2}
\]
Suppose a certified lower bound on nonzero original-lattice energy is \(\nu>0\). An upper bound \(q(D_\ell)<\nu\) forces (2), even when the measured interval for \(\Delta_\ell\) still includes positive values. The same conclusion follows from an exact bounded original-lattice readout that finds zero as the only allowed \(D_\ell\). On any current chart whose candidate set violates (2), this is a preserving strict cut. If the chart already requires \(\Delta_\ell>0\), it certifies emptiness of that covered branch. These are whole-input consequences because the lower bound applies to the original lattice, including the filtered word \(D_\ell\).

One way to price \(D_\ell\) uses its individual integral intervals. A few ambiguous coordinates give a small-dimensional affine original-lattice search. For example, after fixing the other coordinates, compute the resulting coset by HNF and apply an exact fixed-dimension CVP or an appropriate BDD guarantee. Use the actual original metric and any available determinant bound. The bound \(q(D_\ell)\le k^2e\) follows from the triangle inequality and \(J\)-invariance. In calibrated coordinates whose orbit entries are bounded by \(C\), all entries of the calibrated \(D_\ell\) are at most \(kC\) in magnitude.

## Acquire a proper affine section from a coarse branch

Fix a written coarse physical branch and a covector \(\ell\). Assume the attained values of (1) on that branch can be marked, and retain only \(\Delta_\ell=12\) in this trial. Compute the actual Gram
\[
                   H=\sum_{\text{retained physical }x}
                        (1,D_\ell(x))(1,D_\ell(x))^{\mathsf T}.       \tag{3}
\]
If the branch's transfer prices these marked moments, its cost is only a fixed order of physical marks. Each entry uses at most degree eight on the fixed grade. Charge the shape test and the other original branch constraints separately. Nonnegative weights may replace counting weights as long as every retained element has positive weight. The kernel gives all exact affine equations on the attained \(D_\ell\)'s, by positivity of the sum of squares. This calculation is independent of original-prime membership of the physical records. Intersect the computed affine section with the original lattice, using HNF or a bounded exact native congruence on its independent physical coordinates. A paid list in that section through the original energy contains every covered \(D_\ell\). Each such \(D_\ell\) is already the canonical signed rotation, so the original witness can be checked immediately.

A useful affine rank reduction can occur while many individual output coordinates still vary. This handles the case of a broad interval box with several tightly coupled coordinates. The method requires a low measured rank, an affordable list or an applicable BDD guarantee after this projection. It imposes no first-shell forcing theorem for that rank. The list and the shape gate are both paid.

## Lag deficits give unconditional preserving inequalities

For ordinary native coefficient words write \(M_4=T_{0,0,0,0}\) and
\[
 K_d=M_4-T_{0,0,d,d}
    =\tfrac12\sum_i(f_i^2-f_{i+d}^2)^2,\qquad d\ne0 .
\]
The right side is one positive quartic mask on the squared-coordinate difference. Every genuine first-shell word has \(K_d\ge1\). Indeed equality to zero would make its magnitude profile, and therefore its parity support, periodic under \(d\). Then \((f\pm J^df)/2\) would both be nonzero original native words, with average energy \(e/2\). This also gives a strict refinement \(T_{0,0,d,d}\le T_{0,0,0,0}-1\) in the integral fourth-moment relaxation without any measured loss bound.

Use the odd cubic mask \(\psi_d(x)=x_0(x_0^2-x_d^2)\) and put \(D_d=\sum_j\psi_d(J^jf)J^jf\). Its rotation-polynomial multiplier is nonzero, since the nonconstant square profile along a \(d\)-cycle has a strict down-step on an occupied site. For different integer squares, \(|a^2-b^2|\ge |a|\). Thus its coefficient \(\ell_1\)-norm is at most \(2K_d\). A measured bound \(K_d\le k\) gives the same sparse-inverse readout as before, with budget \(2k\). A certified native image box of energy strictly less than the native lower bound now excludes the branch, since \(D_d\) cannot vanish.

When \(K_d=1\), there are exactly two differing entries of the square profile under the shift, one with difference \(1\) and one with difference \(-1\). Consecutive integer squares differing by one are \(0,1\), so only the down-step contributes and \(D_d\) is itself a signed rotation. In particular this covers every ternary word with one hole, for each nonzero lag. On arbitrary ternary words the multiplier's exact \(\ell_1\)-norm equals \(K_d=e-T_{0,0,d,d}\). Since \(D_d\) is original native, a rotated branch can use cheap approximate congruence checks on \(D_d\) itself before computing the affine image Gram. This fixes the unknown orientation through the chosen contraction.

## The full bank spans known kinds of native rotations

At any native first shell some autocorrelation \(C_a=\sum_i f_i f_{i+a}\) is odd. To see this, \(f\bmod2R\) has \(1+X\)-adic order less than \(n/2\), by the integral quarter-turn half-sum argument. The conjugate has the same order, so \(f\bar f\bmod2R\) is nonzero. Its coefficient entries are the \(C_a\bmod2\).

For every \(a,d\) use the cubic mask
\[
 x_0(x_0x_a-x_dx_{d+a}),
\]
with negacyclic indices, and its native image \(D_{a,d}\) as the sum of that mask times each signed rotation. All are linear contractions of the fourth tensor. Let \(S\) be the physical support and assume it is proper, as is automatic through \(e<n\). For one odd \(C_a\), the cyclic sequence \(v_i=f_if_{i+a}\) has an invertible circulant over \(\mathbb Q\). In fact its ordinary polynomial has odd sum; any dyadic cyclotomic divisor other than \(Y-1\) would have value two at \(1\), and \(Y-1\) is excluded by the nonzero sum. Hence the differences \(v-\operatorname{shift}_dv\) span the zero-sum hyperplane. Projecting onto the proper \(S\) is onto, and the coordinatewise \(f_i\) are all nonzero on \(S\). Since the image formula uses coefficients \(f_i(v_i-v_{i+d})\) on the rotations \(J^{-i}f\), we conclude
\[
        \operatorname{span}_{\mathbb Q}\{D_{a,d}:a,d\}
             =\operatorname{span}_{\mathbb Q}\{J^{-i}f:i\in S\}.
\]
Thus any input-priced proper **common superspan** of these image vectors gives a preserving exact original-lattice rank cut, without knowing the good lag or support. If the images are known exactly, greedily intersect the current nonzero space with each signed rotation of the original span when that reduces its dimension. Each intersection corresponds to intersecting translates of \(S\) in the unknown monomial basis multiplied by \(f\). Once two surviving slots differ by a non-period, some translate distinguishes them. Hence the process stops on one coset of the period subgroup \(H\) of \(S\). This space is a genuine \(f'\mathbb Q[J^{n/|H|}]\) line. If \(S\) is aperiodic, including every ternary first-shell support, it is an original rational minimum line.

An upper Gram on all the image vectors can give a small cut even before their values are named. Let the images be in bounded integral coordinates and let \(G\succeq\sum D_{a,d}D_{a,d}^{\mathsf T}\) in those coordinates. If an input-chosen principal block of \(G\) on \(k\) coordinates has determinant below one, the corresponding actual Gram determinant is a nonnegative integer below one and hence zero. A nonzero integral annihilator supported on those coordinates has bounded height \((kM)^k\), where \(M\) bounds the integral coordinate readings, by cofactors on a maximal independent set. Enumerate these possible rows and take the original-lattice hyperplane for each. At polylogarithmic \(k\) and polynomial \(M\) this is quasipolynomial. Some row annihilates all images and hence preserves an original rotation by the span result. A named integral row \(z\) with \(z^{\mathsf T}Gz<1\) gives the hyperplane directly.

The companion rational-span control checks an even-grade \(p=337\) orbit, with odd signed lag three and rational ranks \(3\to1\). For \(p=449,\omega=349,e=7\), the second of two independently audited native orbits has support period four, and the exact contraction span drops \(4\to2\). The terminal Gaussian line contains four original minimum words. For \(p=881,e=7\) the exact span goes \(7\to6\to5\to4\to3\to2\to1\). These particular controls supply audited-orbit data to verify the algebraic decoder. They are independent of the coarse acquisition experiment below. A separate modular theorem recovers the true parity and full original line from the fourth tensor modulo a power of two. [Modular readout](MODULAR_FOURTH_TENSOR_LIFT.md)

## Verified original native controls

The companion replay uses original centered native rows, a fixed scale \(13\) and auxiliary modulus \(29\), and the input-only bank of one coordinate and all signed two-tap cyclic covectors through the half-turn. At input grade \(e\) and trial carry \(b\), the coarse physical source uses the rounded score interval of radius \(\lfloor e/2\rfloor\) about \(13b\) and the raw checksum modulo \(29\). Every genuine word lies in at least one such coarse carry arm. No full original-prime equality is used in building (3).

The finite implementation explicitly scans its physical grade, computes the cubic contractions on \(\Delta_\ell=12\), and stores only their Gram and coordinate extrema per branch. It opens every branch of affine rank at most two. On each, one actual original-prime row fills a free physical pivot digit when available. An independent full original-prime audit runs afterward.

| Input | Tested grade | Physical grade records | Marked records across branches | Nonempty coarse branches | Rank-at-most-two branches priced | Native affine trials | Restored minima |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(n=8,p=337,\omega=191\) | 6 | 3,136 | 126 | 21 | 12 | 14 | 16 |
| \(n=8,p=113,\omega=35\) | 5 | 2,016 | 122 | 21 | 21 | 21 | 32 |
| \(n=8,p=881,\omega=767\) | 7 | 5,504 | 144 | 6 | 6 | 5 | 16 |

At \(p=337\) a two-tap plus reading at lag one with carry zero yields an affine section of dimension two while seven ordinary coordinates of \(D_\ell\) vary. Its original native slice gives one orientation, and restoring the orbit yields all sixteen minima. The \(p=113\) minima have only unit occupied digits. The one-coordinate cubic cancels there, but the written two-tap bank still gives both signed orbits. The independent audits also certify the lower empty grades. The scale and modulus were selected during exploratory fixture screening. The replay measures actual moment and readout work, with no general complexity claim for acquiring those moments on a dense chart.

For \(p=881\) every signed two-tap cubic-excess sensor misses \(\Delta_\ell=12\) on the entire native first shell. The replay instead uses the \(K_d=1\) lag-deficit shape and applies the same fixed auxiliary score and modulus to \(D_d\) itself. It computes the coarse affine sections of that image without any exact native check. Four sections return a genuine orientation, and together their rotations are all sixteen independently audited minima.
