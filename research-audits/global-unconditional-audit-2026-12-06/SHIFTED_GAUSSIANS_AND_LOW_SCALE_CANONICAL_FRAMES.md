# Shifted module Gaussians and canonical-adapted compact frames

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

Chapter 35 already prepares a module Gaussian at an arbitrary written rational center. Its width has no center-distance factor, and its bounded circuit cost depends on the center through its written bit height. We apply that proved theorem directly to local frame targets. The result improves the available canonical-adapted frame scale to \(O_r(n\sqrt{\log n}/\varepsilon)\), with a fixed original-height exponent. Every accepted frame satisfies verified deterministic inequalities and retains every original first in its resulting coefficient cap. This is a frame construction, not a shortest-word optimizer.

## 1. Input, scales, and conclusion

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\geq2\) dyadic, and let \(L\) be a positive rational marked lattice of native rank \(r\geq1\) and ordinary dimension \(N=nr\). Its ordinary basis and rational Gram are supplied, and the integral mark is an isometry representing multiplication by \(\zeta\). No free \(R\)-basis is assumed.

Compute the certified canonical chain
\[
 0=L_0<L_1<\cdots<L_t=L,
 \qquad k_i=\operatorname{rk}_R L_i,
 \qquad
 \alpha_i=\operatorname{nd}(L_i/L_{i-1}).
                                                               \tag{1}
\]
Here normalized determinants are length scales, and quotients have their actual projection metrics. The scales strictly increase. Assign a scale \(a_j=\alpha_i\) to each \(k_{i-1}<j\leq k_i\), and put \(S=\operatorname{diag}(a_1,\ldots,a_r)\).

The rational invariant metric is the normalized trace of a positive Hermitian form at the \(n/2\) complex places:
\[
       \|x\|^2=\frac2n\sum_{\sigma\ {\rm complex}}
                                      \|x_\sigma\|_\sigma^2.   \tag{2}
\]
For example the field-valued form is recovered from the original bilinear form by
\(h(u,v)=\sum_{j=0}^{n-1}b(u,J^jv)\zeta^j\).
This is ordinary finite Fourier coefficient recovery, not a hidden Hermitian chart.

Fix rational \(0<\varepsilon\leq1/4\). We construct \(f_1,\ldots,f_r\in L\), with \(f_j\in L_i\) when \(k_{i-1}<j\leq k_i\), and a positive integer power of two \(T\), such that at every complex place
\[
 (1-\varepsilon/4)T\|Sz\|
       \leq\|F_\sigma z\|_\sigma
       \leq(1+\varepsilon/4)T\|Sz\|,\qquad z\in\mathbb C^r,
                                                               \tag{3}
\]
where \(F e_j=f_j\). In particular \(F\) is invertible over \(K\), and its initial \(k_i\) columns span \(KL_i\).

The smallest scale \(T\) used below satisfies
\[
       T=O_r\!\left(\frac{n\sqrt{\log(2n)}}{\varepsilon}\right).
                                                               \tag{4}
\]
Larger written powers of two may also be used. If
\[
        I_F=[L:FR^r],\qquad Q=I_F^{1/N},
 \]
then the exact index obeys
\[
            (1-\varepsilon/4)T\leq Q
                            \leq(1+\varepsilon/4)T.             \tag{5}
\]
The failure probability can be made any supplied rational \(0<\delta\leq1/2\) by bounded repetitions, without increasing \(T\). The dependence on \(\delta\) is logarithmic.

## 2. The shifted sampler is already proved

For a marked lattice \(M\) of ordinary dimension \(d\), define
\[
 \eta_{\rm det}(M)=1/\operatorname{nd}_{\min}(M^*).
\]
For \(M=L_i\), this equals \(\alpha_i\), the last scale of its canonical chain.

Chapter 35, Theorem 2, has the following explicit interface. Supply any rational center \(c\in\operatorname{span}_{\mathbb Q}M\), a bound \(\lambda\geq\eta_{\rm det}(M)\) with rational square, and a rational state accuracy \(0<\epsilon_{\rm st}\leq1/2\). If \(s^2\) is rational and
\[
       s\geq100\sqrt{d+\lceil\log_2(1/\epsilon_{\rm st})\rceil}
                                                       \lambda, \tag{6}
\]
its bounded circuit prepares \(D_{M,s,c}^{1/2}\), including clean reference ancillas, within vector norm \(\epsilon_{\rm st}\). Its measured output is within the same total variation distance. Its cost is
\[
  2^{O((h+1)^4\log^2(2n)+(h+1)^8)}
       \operatorname{poly}(\beta,\log(1/\epsilon_{\rm st})),      \tag{7}
\]
where \(h\) is the native rank and \(\beta\) includes the actual center, metric and width. The polynomial exponent is absolute.

There is no centered-only restriction to extend. Chapter 35 applies the finite Fourier theorem to \(M^*\), in the scaled metric \(s^2b\), with center \(s^{-2}c\). The center is inserted by a unitary phase. The decoder's residual distribution and its bounded canonical clock do not depend on that phase. The dual-label transport gives exactly \(D_{M,s,c}\), rather than an unspecified translate. Chapter 6 includes the normalization and all decoder scratch in its full-state bound; no successful coset or unknown shifted Gaussian mass is postselected.

At the width (6), Chapter 35 also proves
\[
      \xi:=\rho_{1/s}(M^*\setminus\{0\})
                              \leq\epsilon_{\rm st}^2/256.      \tag{8}
\]
Poisson summation therefore gives, for every real center \(z\),
\[
 \rho_s(M-z)=\frac{s^d}{\det M}(1+e_z),
                    \qquad |e_z|\leq\xi.                       \tag{9}
\]
In particular the required shifted normalization is uniformly bounded away from zero. There is no factor depending on a numerical index, a target's distance from \(M\), or a useful-coset probability.

## 3. A uniform directional tail at every center

Let \(X\) have the exact mathematical distribution \(D_{M,s,c}\), and let \(\ell\) be any real linear functional on \(\operatorname{span}_{\mathbb R}M\). Completing the square gives
\[
 \mathbb E\exp(t\ell(X-c))
   =\exp\!\left(\frac{s^2t^2\|\ell\|_*^2}{4\pi}\right)
     \frac{\rho_s(M-c-s^2t\ell^\#/2\pi)}
          {\rho_s(M-c)}.
                                                               \tag{10}
\]
By (9) the ratio is at most \((1+\xi)/(1-\xi)\leq2\). Chernoff's inequality with \(t=2\pi u/(s^2\|\ell\|_*^2)\), and then the opposite sign, proves
\[
       \Pr(|\ell(X-c)|\geq u)
           \leq4\exp\!\left(-\frac{\pi u^2}
                                      {s^2\|\ell\|_*^2}\right). \tag{11}
\]
The zero functional is treated directly. The shifted argument of the numerator in (10) is used only in the mathematical identity and need not be a rational circuit input.

Choose an orthonormal complex coordinate at one place of \(KM\). By (2), either of its real component functionals has squared dual norm \(n/2\) in the full real metric. Splitting a complex absolute value into real and imaginary parts gives
\[
   \Pr\bigl(|(X-c)_{\sigma,j}|\geq u\bigr)
           \leq8\exp\!\left(-\frac{\pi u^2}{ns^2}\right).       \tag{12}
\]
This bound is uniform in the center, the source's anisotropy, and the chosen local orthonormal coordinate. No independence between places or coordinates is asserted or needed.

## 4. Actual rational approximations to the targets

Acquire a \(K\)-basis \(b_1,\ldots,b_r\) adapted to (1), by exact elimination on the written ordinary bases. At each complex place, Gram--Schmidt in the physical Hermitian metric gives an orthonormal basis \(e_{\sigma,1},\ldots,e_{\sigma,r}\) adapted to the same flag. For each column \(j\) in block \(i\), the desired target has local components
\[
                      t_{\sigma,j}=T\alpha_i e_{\sigma,j}.      \tag{13}
\]
The conjugate components are chosen conjugately. This defines a real vector in \(\operatorname{span}_{\mathbb R}L_i\); it need not be an algebraic vector with these components exactly.

We compute a rational center \(c_j\in\operatorname{span}_{\mathbb Q}L_i\) satisfying
\[
           \|c_j-t_j\|\leq\frac{\alpha_i}{16\sqrt n}.            \tag{14}
\]
Consequently every local error is less than \(\alpha_i\), by (2). This step does not assume a supplied orthonormal \(K\)-basis. Express the real target in the actual ordinary HNF basis of \(L_i\), approximate those real coefficients by rationals, and retain that rational linear combination.

All approximations here have polynomial original bit height. To see this without a numerical conditioning assumption, form the rational Gram of the \(n\) rotations of the adapted \(K\)-basis. Its determinant and trace give explicit lower and upper bounds \(2^{-\operatorname{poly}(\beta)}\) and \(2^{\operatorname{poly}(\beta)}\) for its eigenvalues. Under the normalized Fourier decomposition, these also bound all local positive Gram matrices. The same determinant argument bounds every nonzero Gram--Schmidt denominator. The \(\alpha_i\) are positive roots of rational quotient Gram determinants and have logarithmic size polynomial in the original input.

Thus approximating the embeddings, positive square roots, \(\alpha_i\), and the coordinate solution to a predetermined polynomial number of bits proves (14). An input-computable norm bound for the HNF basis converts coordinate errors into the required physical error. Only \(\log T\), rather than numerical \(T\), enters this precision. No equality comparison between independently approximated algebraic orthonormal vectors is required.

## 5. Parameters and one verified batch

Set
\[
 \epsilon_{\rm st}=\frac1{128r},\qquad
 \ell=\left\lceil\log_2(128r)\right\rceil.
 \]
Choose the least integer \(\ell_1\geq1\) with \(2^{\ell_1}\geq512rN\), and put
\[
                 W^2=10000\,n(N+\ell)\ell_1.                    \tag{15}
\]
For each canonical term choose \(\lambda_i^2\in\mathbb Q_{>0}\), using rational root comparisons, such that
\[
                  \alpha_i\leq\lambda_i\leq2\alpha_i.
\]
Choose any integer power of two \(T\) satisfying
\[
                         T^2\geq400r^2W^2/\varepsilon^2.         \tag{16}
\]
The least such power has \(T<40rW/\varepsilon\), proving (4).

For the column \(j\) in block \(i\), sample near its rational center (14) in the actual lattice \(L_i\), with
\[
               s_i^2=10000(nk_i+\ell)\lambda_i^2.               \tag{17}
\]
These inputs meet (6). Apply (12) with \(u=W\lambda_i\). There are \(nk_i/2\leq N/2\) complex coordinates across all places, so the exact Gaussian's probability that any one exceeds this threshold is at most
\[
          4N e^{-\pi\ell_1}\leq4N2^{-\ell_1}\leq\frac1{128r}.   \tag{18}
\]
On the complementary event every local vector error has squared norm at most \(rW^2\lambda_i^2\). The implemented sample's additional total variation error is \(1/(128r)\).

Now check the actual returned word for membership in \(L_i\). At every complex place compute a certified interval for
\(\|f_j-c_j\|_\sigma^2\),
of width at most \(rW^2\lambda_i^2\). Accept the column only if every interval's upper endpoint is at most
\[
                         4rW^2\lambda_i^2.                     \tag{19}
\]
Reject ambiguous or failing checks on a fixed clock. The good event in (18) passes these tests with a strict margin. Every accepted column satisfies (19) exactly, independently of the probability analysis.

The interval computation is polynomial-bit arithmetic on the actual field-valued Hermitian norm. Its comparison threshold is rational. The finite sampler's output coordinates have a uniform polynomial height by Chapter 35, so a single polynomial precision bound works for all its outputs. A correct interval never falsely accepts a norm above (19); equality or proximity to the outer threshold cannot force an unbounded refinement loop.

Sample and verify all \(r\) columns as one batch. Conditional on any earlier outcomes the same uniform estimate applies, and a union bound gives failure probability at most \(1/64\). No assumption of independence between the locally observed errors is used. Rejected batches are explicitly discarded as recognized construction failures, not conditioned upon an unknown first-bearing event.

## 6. From verified columns to a flag frame

For any accepted column \(j\) in block \(i\), (14), (19), and \(\lambda_i\leq2\alpha_i\) give
\[
       \|f_{\sigma,j}-T\alpha_i e_{\sigma,j}\|_\sigma
            \leq(4\sqrt r\,W+1)\alpha_i
            \leq5\sqrt r\,W\alpha_i.                          \tag{20}
\]
Thus the matrix of normalized column errors, after division of column \(j\) by \(a_j\), has operator norm at most its Frobenius norm:
\[
 \|(F_\sigma-T E_\sigma S)S^{-1}\|_{\rm op}
                                  \leq5rW\leq\varepsilon T/4. \tag{21}
\]
Here \(E_\sigma\) is the local orthonormal frame, an isometry. The singular-value bounds in (21) prove (3) for all complex vectors. In particular each \(F_\sigma\) is invertible and the actual \(f_j\) are \(K\)-independent. Their exact membership in the appropriate \(L_i\) makes the free frame flag-adapted.

The index computation is independent of original height because the canonical determinant factors cancel. In normalized-trace coordinates, the ordinary covolume of the free frame is the product of the local complex determinant absolute values squared. Equation (3) therefore gives
\[
 ((1-\varepsilon/4)T)^N\prod_{j=1}^r a_j^n
   \leq\det(FR^r)\leq
 ((1+\varepsilon/4)T)^N\prod_{j=1}^r a_j^n.
\]
On the other hand the determinant product along (1) says exactly
\[
                         \det L=\prod_{j=1}^r a_j^n.
\]
Dividing proves (5). The actual integer \(I_F\) is computed by HNF, with no ideal factorization. For the minimal choice (16),
\[
       \log I_F=O_r\bigl(n(\log(2n)+\log(1/\varepsilon))\bigr).  \tag{22}
\]
This does not assert that the finite quotient is cyclic, odd, or has unit coordinates.

## 7. Exact objective and simultaneous retention of all firsts

Compute the actual overmodule
\[
                  V=F^{-1}L\supset R^r.
\]
Keep the original pulled-back quadratic form \(q_F(z)=q_L(Fz)\), and write \(q_0(z)=n^{-1}\sum_j\operatorname{Tr}(z_j\bar z_j)\) for the coefficient norm. The original pulled-back Gram is rational and is computed exactly. No optimization is performed in a replacement flat objective.

Taking normalized traces in (3) gives
\[
 (1-\varepsilon/4)^2T^2\sum_j a_j^2q_0(z_j)
       \leq q_F(z)\leq
 (1+\varepsilon/4)^2T^2\sum_j a_j^2q_0(z_j).                    \tag{23}
\]
An ordinary Minkowski cube in the first canonical term gives
\(\mu(L)\leq nk_1\alpha_1^2\leq N\alpha_1^2\).
For completeness, the term's covolume is \(\alpha_1^{nk_1}\); a cube of side just larger than \(2\alpha_1\), in physical orthonormal coordinates, contains a nonzero word by Minkowski's theorem, of squared norm approaching \(nk_1\alpha_1^2\).

Since every \(a_j\geq\alpha_1\), every original first \(x=Fz\) satisfies the same deterministic coefficient bound
\[
             q_0(z)\leq
             U:=\frac{N}{(1-\varepsilon/4)^2T^2}.               \tag{24}
\]
The chosen \(T\) makes \(U<1/4\), so these words are coefficientwise centered. Equation (5) also bounds this cap by a constant times \(N/Q^2\). Every accepted frame has this property for every original first; no useful-frame probability is left uncharged. Any later solver must still use the exact original \(q_F\), and the inverse map \(z\mapsto Fz\) is exact.

## 8. Bounded clocks, confidence, and total cost

Compute (1) with Chapter 31's bounded certified algorithm and retries. If these attempts all fail, return recognized failure. All completed chains are correct. Given one such chain, center construction is deterministic, and each batch above has acceptance probability at least \(63/64\). Repeat batches a prescribed \(O(\log(1/\delta))\) times; if none passes, return recognized failure. Allocating half the failure budget to the filtration and half to batches proves overall failure at most \(\delta\).

The center coordinates, rational widths, actual term bases, local verification thresholds, and sampled output coordinates all have polynomial original height, with additional polynomial dependence on \(\log T\) and \(\log(1/\varepsilon)\). Every Gaussian circuit uses the already-proved native rank at most \(r+1\) decoder. With fixed \(r\), the total bounded cost is
\[
 2^{O((r+1)^4\log^2(2n)+(r+1)^8)}
     \operatorname{poly}\bigl(\beta,\log(1/\varepsilon),
                             \log T,\log(1/\delta)\bigr),       \tag{25}
\]
after enlarging absolute exponents to include all \(r\) sample blocks and verifications. These exponents are fixed on original written height. Numerical \(T\), the quotient index, and a count of its cosets never appear as loops. The dependence on \(r\) is charged by the displayed rank budget, rather than hidden in a claimed uniform polynomial.

The success analysis is distributional, but correctness of every returned frame is deterministic from its certified chain, rational centers, and interval inequalities. The Gaussian circuits require no postselection and do not need to return a sample-probability certificate. Their state approximation only affects the probability of a batch passing the exact output tests.

This construction replaces neither the deterministic frame theorem nor its arithmetic guarantees. It supplies a sharper quantum frame scale through the already-proved shifted Gaussian interface. It introduces no first-bearing Fourier equation, no claimed proper-ideal progress rate, and no all-input exact-SVP conclusion.

## 9. Operative sources and readback

The full shifted preparation interface is [Chapter 35](../../manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), Sections 3--6 and Theorem 2. The normalization and finite Fourier proof is [Chapter 6](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), Sections 1--3. [Chapter 31](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) supplies the certified canonical chain and its fixed original-height clocks.

This note supplies the complete finite construction, constants, determinant cancellation, confidence and original-first quantifiers.
