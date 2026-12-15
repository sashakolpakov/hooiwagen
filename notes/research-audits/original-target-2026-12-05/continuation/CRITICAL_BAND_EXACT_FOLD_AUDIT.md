# Exact folding, a finite interval certificate, and its limit

This is an independent algebraic audit of [relative-norm decoding](../../../CRITICAL_BAND_NORM_FOLDING.md). It supplies a finite rational test for the interval shell and identifies what iterating the same norm operation cannot improve. It does not solve the remaining quasipolynomial problem at the scale `B=2^n`.

Let `n` be a power of two, `J` the signed shift, and
\[
 G=A I-B(J+J^{\mathsf T}),\quad B>0,\quad
 \beta_1=2\cos(\pi/n)<a=A/B<2.
\]
Write `D=I−J`, `y=Dx`, and
\[
 h(X)=\frac{a-X-X^{-1}}{2-X-X^{-1}},\qquad
 q_G(x)=Bq_h(y).
\]
The physical difference words are `DR`. Since `det D=2`, this is the index-two sublattice of integer coefficient words with even coordinate sum. In particular their squared ordinary coefficient norms are even.

## The exact child remains in the same rational family

For `m|n`, put `d=n/m`, `Z=X^m`, and `F_m(a)=2T_m(a/2)`. Products over the `m` roots of `X^m−Z` give
\[
 N_{K_n/K_d}(h)=
 \frac{F_m(a)-Z-Z^{-1}}{2-Z-Z^{-1}}.                 \tag{1}
\]
For example, the two-factor numerator is
`(a−X−X⁻¹)(a+X+X⁻¹)=a²−2−Z−Z⁻¹`.
Iteration uses `F_{2m}(a)=F_m(a)^2−2`. This proves (1) without numerical Fourier approximations. The new parameter is still above `2cos(π/d)` and below two, because `a` lies between `2cos(π/n)` and two and `m≤n/2`.

The listed child is an arbitrary word `z∈O_{K_d}`. Replacing it by `v=(1−Z)⁻¹z` therefore gives an element of the index-two overideal `(1−Z)⁻¹O_{K_d}`, not necessarily an integer word. A child solver restricted to `v∈O_{K_d}` would omit a coset. The parent's final membership test does not justify removing that child coset in advance.

Put `Ψ_n(a)=2T_{n/2}(a/2)>0`. Since the conjugate values of `X+X⁻¹` have multiplicity two,
\[
 \det H=\frac{\Psi_n(a)^2}{4},\qquad
 g_H=(\Psi_n(a)/2)^{2/n},\qquad
 g_{N(h)}=g_H^m.                                     \tag{2}
\]
All identities use squared-length determinants. Evaluating `Ψ_n` by doubled-angle recursion takes polynomial bit time, including denominators.

## A finite, rational certificate for the complete interval ball

For `n≥512`, the check
\[
                   \Psi_n(A/B)>2^{1-n/8}              \tag{3}
\]
certifies that every nonzero physical word of energy at most `2B` is a signed proper interval. Its entire shortest shell consists of the `2n` signed rotations of an interval of length `n−1`, with squared length
\[
                         2B+(A-2B)(n-1).
\]
The assumptions `G≻0` and `A<2B` can be checked by rational inertia and comparison. Thus (3) is a finite rational certificate, not a test requiring an unknown asymptotic cutoff.

**Proof.** Split `y` into its first Fourier pair `f` and orthogonal residual `e`. Let `λ_k=4sin²(kπ/(2n))`. The cap implies
\[
 \|e\|^2\le C_n=\frac2{1-\lambda_1/\lambda_3}\le\frac{16}7.
\]
For `n≥8`, the last inequality follows from `λ_3/λ_1=(3−4sin²(π/(2n)))²>8`.

Use four interleaved blocks of degree `d=n/4`. The relative-norm inequality gives a sum of their child costs at most two. Each nonzero integral block has child cost at least its squared determinant scale: the arithmetic-geometric mean bound and the nonzero integer field norm give `q_W(z)≥g_W`. By (2) and (3), `g_W>1/2`. Consequently at least one block is zero.

Write the sinusoid `f` with amplitude `Y`. On the zero block its squared norm is `dY²/2`, so
\[
 Y^2\le2C_n/d\le1/28<9/196.
\]
For any integer word `y`,
\[
 \|y-f\|^2\ge\|y\|^2-2Y\sum_j|y_j|
              \ge(1-2Y)\|y\|^2.
\]
If a nonzero physical word is not a proper signed interval, its even squared coefficient norm is at least four. Since `Y<3/14`, this would force `\|e\|²>16/7`, a contradiction. A physical word of squared coefficient norm two has two signed unit entries; applying `D⁻¹` produces exactly a proper signed interval. Its length-`k` energy is `2B+(A−2B)k`, which decreases strictly with `k`. This proves the claim.

The finite gate has the same `n²2^(n/8)` asymptotic scale as the [four-block endpoint](CRITICAL_BAND_QUANTUM_RANGE.md). Indeed at `a=β₁`, the product of all nonsoft weights has the exact limit
\[
 P_0=\lambda_1^2\Psi_n'(\beta_1)^2/4
    =\frac{n^2}{4}\tan^2(\pi/(2n))>(\pi/4)^2.
\]
Every bulk weight increases with `a`, so this is also a finite lower bound away from the limiting singularity.

## Iterating relative norms does not enlarge the trace range

For the unchanged total parent cap two, folding to total index `m` requires a child cap `2/m`. Its exact cutoff-to-determinant ratio is
\[
             R_m=\frac2m(\Psi_n(a)/2)^{-2m/n}
                =\frac2{m g_H^m}.                     \tag{4}
\]
Successive relative norms compose. Repeated folds therefore give exactly (4) at the product of their indices; they do not produce a new determinant advantage.

When `B/(A−Bβ₁)=2^(αn+O(log n))`, `g_H→2^(−2α)`. The limiting trace condition `R_m<c₀`, with `c₀=1.73345844…`, requires
\[
 \alpha<\frac{\log_2(c_0m/2)}{2m}.
\]
Among powers of two `m≥2`, the maximum is at `m=4`, giving `0.22420665…`. For all `m≥4` the displayed right side decreases along doubling; direct comparison shows that `m=4` beats `m=2`. Letting `m` grow does not improve this bound.

At the harder constant-gap rail `B=2^n`, `g_H→1/4`, so `R_m→2·4^m/m` for fixed `m`. More uniformly, once `g_H<1/2`,
\[
                 R_{2m}/R_m=1/(2g_H^m)>1.
\]
Already `R_1=2/g_H>4>c₀`, so no positive dyadic index passes this particular trace test. This is an obstruction to repeatedly applying the same relative-norm lower bound, not to exact SVP or to a solver using additional relations among the blocks.

The [certified parent list](CRITICAL_BAND_QUANTUM_RANGE.md) prices the constant-gap family directly: its original cap is a bounded multiple of the unary slope. The folding obstruction above still applies to the particular trace test. The [classical enumeration](CRITICAL_BAND_SUBEXPONENTIAL_SVP.md) takes \(2^{O(n/\log n)}\) times a polynomial in the input length on this family.