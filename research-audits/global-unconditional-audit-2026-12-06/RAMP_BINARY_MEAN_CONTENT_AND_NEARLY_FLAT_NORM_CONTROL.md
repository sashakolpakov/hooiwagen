# Ramp-bank mean content and a nearly flat norm control

Analytical companion, 10 December 2026. Root proposed replacing the common evaluation constant by the actual mean obstruction; Socratic peer proves the finite estimate below. Root independently checked its elementary factorial bounds.

## 1. Actual content and a coefficient-specific consequence

Retain exactly the dense ramp family and actual radial image Gamma_B of [exact energy radial images of the dense binary bank](EXACT_ENERGY_RADIAL_IMAGES_OF_THE_DENSE_BINARY_BANK.md), reviewed private-precursor SHA256 857c03dd0d837c10ff2c691e03034306ef18cc06949a79d2fe4a600d4d80fce2. In particular n>=8 is dyadic, m=n/2, I bar(I)=R, B>=1 is an INTEGER, A=sum_(r<m)(r+1)tau^r, Y=chi_A, and the nonradial columns are Y^(h-j)(tau Y)^j. The source has finitely many energy congruences containing B, optionally the stated two5-unit restriction; the coefficient image comes from a finite radial lift on that UNBOUNDED source. Set

    L=m(m+1)/2,  T=hL,  h<(3^m-1)/(8m),
    C_h=h! product_(r=1)^(m-1)(hr)!,  s_B=(mB)^T/(m)_T,
    nu'=h(log_2 m+2)+v_2(h!)+ceil(2h/n)+ceil(T/n),
    D'=2^(nu') ((2h)!)^2.                                    (1)

The cited proof gives the exact bilinear content bound a0>=s_B C_h/(D')^2 for H_B(F)=E_(q0=B) q0(F). Here and below log denotes the natural logarithm. Define

    E(m,h,B)=T(log(2B)-1/2)-2hm log(hm)-m log(T+m)-1-2 log D'.  (2)

Then a0>=exp(E(m,h,B)). If E(m,h,B)>0, EVERY nonzero coefficient in the actual image has H_B(F)>1, and therefore

    sup_(q0(x)=B) q0(F(x)) > 1.                               (3)

This conclusion does not use a common kappa and cannot be evaded merely by computing a sharper coefficient-specific supremum. The reason is elementary: H_B/a0 is a positive integral form on the actual lattice, so every nonzero vector has H_B>=a0, and a supremum is at least its mean. For every fixed polynomial bound h<=n^c, condition(2)>0 holds for all sufficiently large n and EVERY integer B>=1. This is a full-real-sphere statement for the specified ramp function space and source; it is not a statement that no equation vanishes on an actual finite first shell.

## 2. A separate flat-phase corollary

The radial-image containment also gives a simpler coefficient-specific bound at B>=2, without a sphere factorial estimate. In the real reference choose one representative per conjugate pair and vary all phases independently with |sigma(x)|^2=B. Every output embedding of f_j has a distinct phase frequency as j varies, because e_j-e_l=(j-l)(m-N_H) is nonzero; applying an embedding only permutes these frequencies or changes all their signs. Phase orthogonality therefore gives the exact identity

    E_flat_phases q0(F_c)=B^T sum_j q0(c_j).

For nonzero c in Gamma_B, some D'c_j is nonzero in the unitary ideal J_j^(-1). Its q0 is a positive integer, while all the other q0 values are nonnegative. Consequently

    sup_(q0=B) q0(F_c) >= B^T/(D')^2.                         (3a)

If B^T>=(D')^2, no coefficient-specific strict supremum bound below1 is possible. For polynomial h and every B>=2 this threshold holds for all sufficiently large n under the finite degree guard(1). The assertion is independent of the chosen coefficient metric: it uses the actual coefficient lattice and the complete flat torus in the reference. It remains valid for any reference containing that torus, but makes no assertion for a smaller source-specific reference that omits it. The mean-content result in Section1 additionally treats B=1 asymptotically.

## 3. A finite elementary factorial estimate

For every integer k>=1, integral comparisons for log give

    k log k-k <= log(k!) <= k log k-k+log k+1.

Since (m)_T=T! product_(i=1)^(m-1)(T+i)/(m-1)!, one obtains

    log((m)_T) <= T log T-T+m log(T+m)+1.

Put Delta=h(m-1) and S=T-Delta, the sum of the factorial arguments in C_h. The lower factorial bound yields

    log C_h >= S log h+h sum_(r=1)^(m-1) r log r-S.

The increasing function x log x gives

    sum_(r=1)^(m-1) r log r
       >= integral_1^m x log x dx-m log m
       = (m^2/2-m)log m-m^2/4+1/4.

Using T=hm(m+1)/2 and log(1+1/m)<=1/m, the last display implies

    h sum_(r=1)^(m-1) r log r
       >= T log(m+1)-T/2-(3/2)hm log m-h(m/4+1/2).

Combining these bounds and dropping the positive Delta term gives log(s_B C_h) at least T(log(2B)-1/2)-m log(T+m)-1 minus

    (3/2)hm log m+Delta log h+h(m/4+1/2).

For m>=4 and h>=1 this last expression is at most2hm log(hm): after replacing Delta by hm, the surplus is hm log h+(hm/2)log m-hm/4-h/2>=0. Hence the explicit finite bound is

    log(s_B C_h)
       >= T(log(2B)-1/2)-2hm log(hm)-m log(T+m)-1.              (4)

Together with the inherited actual-content bound, this proves(2)-(3). No numerical evaluation or asymptotic Stirling approximation is needed for the finite statement. For h<=n^c, the negative terms in(2) are O_c(hm log m), including 2 log D'=O(h log(hm)+hm), whereas the leading term at B=1 is h m(m+1)(log2-1/2)/2. Its coefficient is positive. This proves the stated eventual conclusion, without claiming a uniform small-dimensional threshold.

The finite sign condition can also be certified without transcendental arithmetic: s_B C_h and (D')^2 are written positive rational numbers, and the stronger exact test s_B C_h>(D')^2 directly proves a0>1. Their acquisition and comparison charge numerical n,h, written B bit length and the original input/lift heights. The displayed exponential bound is a proved sufficient analytic estimate, not a new oracle.

## 4. Nearly flat density does not have the same mean growth

For a contrasting explicit family take the FREE source I=R, let N_H denote the relative norm K/Q(i), and replace A by A_k=1+k sum_(r<m)tau^r, for integer k>=1. Its support is all m taps, with exponents k+1 at the identity and k elsewhere. It is regular over QH: its eigenvalue on the invariant line is km+1 and on all other characters is1. The corresponding tag is

    Z(x)=N_H(x)^k x.

It is integral on R. In the binary bank containing Z and tau Z, the natural coefficient (1,0) is therefore in the actual R-valued lattice and remains in any specialization image containing constant radial lifts. On the real sphere q0(x)=1, write the m independent complex coordinates as z_1,...,z_m, so sum |z_r|^2=m. Every embedding of N_H(x) has the same absolute value, and

    q0(Z(x))=|N_H(x)|^(2k)=product_r |z_r|^(2k)<=1.

AM-GM gives equality only when every |z_r|^2=1. That set has spherical measure zero for m>=2, so the exact mean and supremum are

    0 < H_1(1,0)=m^(km)(k!)^m/(m)_(km) < 1,
    sup_(q0=1) q0(Z)=1.                                     (5)

The rational mean follows from the same elementary complex-sphere moment formula used for the ramp Gram. Thus the actual bilinear content of this free-source binary bank is at most H_1(1,0)<1. The ramp conclusion a0>1 cannot be extended just from dense support, regularity or large physical degree. Conversely this control does NOT pass the strict supremum test: its maximum is exactly1. It supplies no high-minimum family.

This flat control retains a paid reader. For a nonzero exact label z=Z(x), solve v^(km+1)=N_H(z) in E=Q(i), then put x=z/v^k and check original membership and metric; there are at most km+1 proposals. For a nonzero homogeneous binary equation in Z,tau Z of degree h, the common factor N_H(x)^(kh) is nonzero on every nonzero field word. Removing it leaves a binary equation in x,tau x, hence at most h possible ratios tau x/x and at most h Gaussian lines. Actual ideal intersections and the original rank-two minimum/all-ties readout remain charged. Numerical degree and algebraic heights are paid; no root-hit probability is introduced. Common norm factors and their primitive relation readout are an existing design pattern, not a new general supplier; the exact nearby prior [dense norm and quartic relation readout](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/DENSE_NORM_AND_QUARTIC_RELATION_READOUT.md) (working source SHA256 8de9ce7dc9980e99ed7ebb491a988c5d70d364325eeadc724bae70b0693e5eb8) was freshly read, while the elementary norm-times-linear inverse just given is self-contained.

## 5. Scope

The new ramp conclusion concerns the actual finite-radial image, its NATURAL full-sphere mean and the same finite degree guard. It strengthens a common-kappa failure to failure of every coefficient-specific strict full-sphere bound for this bank. Additional word-dependent source restrictions, capped-source arithmetic, other nonradial exponents, or a smaller minimum-containing reference are outside it. The nearly flat example identifies a real escape from the mean-growth argument, not a passing certificate or unrestricted exact-SVP algorithm.

## 6. A separate larger-degree corollary and its dimension cost

The existing conclusions extend to every growth regime log h=o(m). Indeed the exact first two normalized losses in E/T are 4log(hm)/(m+1) and 2log(T+m)/(h(m+1)), and log D'=O(h log(hm)+hm). Consequently

    E/T=log(2B)-1/2
        -O(log(hm)/m+1/m+log(T+m)/(hm)),                       (6)

with an absolute implied constant for m>=4,h>=1. All losses tend to zero under log h=o(m). Thus E>0 eventually for every integer B>=1, uniformly in B. The finite degree guard h<(3^m-1)/(8m) is automatic eventually in this regime. Separately, 2log D'/T tends to zero, so the flat-torus threshold B^T>=(D')^2 holds eventually for every B>=2. The exact finite tests, rather than this asymptotic wording, govern individual small inputs.

This includes every quasipolynomial numerical degree h<=exp(C(log n)^a), with fixed C and a>=1. The actual specialized ordinary coefficient rank is d=n(h+1); the physical degree is T=h m(m+1)/2. Both are quasipolynomial in n. A decoder priced as exp(O(log^2 d)) times a fixed polynomial in its written height composes to exp(O((log n)^(2a))) times that height factor. Thus the result addresses general quasipolynomial dimension cost, not a uniform strict exp(O(log^2 n)) bound for superpolynomial h. The latter strict bound follows in the polynomial-h regime. There is no small module-rank B(b) call hidden in this ordinary-dimensional accounting.

For the whole-source R-valued binary bank, the pinned [deterministic-character theorem](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) (SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b) acquires the complete value module and its R-valued dual in polynomial time in n,P,T and written height, with P=h+1. The [natural-Gram companion](DENSE_BINARY_NATURAL_GRAM_AND_EXACT_FIRST_PRIMAL_CONTENT.md) Section3 proves that the pure selected5 binary coefficient lattice EQUALS this whole-source lattice under h<(5^m-1)/(4m), a guard implied by(1); thus the same acquisition applies. This is not a polynomial-cost assertion for the general paired mixed bank. For an arbitrary finite-energy radial lift the exact image acquisition remains an additional priced premise, as stated in the radial companion; large h does not remove it. Once a bank with quasipolynomial written size and height bounded by a quasipolynomial dimension factor times a fixed polynomial in original input bits is acquired, the ordinary Gram/content operations, decoder and numerical-degree native reader preserve general quasipolynomial cost with a fixed original-bit exponent. This paragraph adds a scope corollary; it does not alter any finite theorem, source or reference hypothesis above.

Reviewed private precursor of this note: SHA256 `cf2c4e9a2c96b755d24a3540ab7657c18f68e4c9b4db12c8f53199d761391c2e`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
