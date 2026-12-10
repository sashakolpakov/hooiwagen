# Dense binary natural Gram and its first exact primal content

Analytical companion, 10 December 2026. Socratic peer computes the actual field-valued coefficient arithmetic and natural sphere metric; proof auditor independently checks the h=1 identity. This is a single-field-equation test. The earlier complete joint-label counting theorem is not used.

## 1. The dense homogeneous bank and exact natural Gram

Let n>=8 be dyadic, m=n/2, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), tau(zeta)=zeta^5 and H0=<tau>=Gal(K/E). Put A=sum_(r=0)^(m-1)(r+1)tau^r, L=m(m+1)/2 and Y(x)=chi_A(x). For h>=1 consider F_a=sum_(j=0)^h a_j Y^(h-j)(tau Y)^j. Its physical degree is T=hL. The coefficient bank Gamma is the ACTUAL R-valued integrality lattice in K^(h+1), not the scalar-trace dual alone. As an ordinary lattice it has rank n(h+1).

For a written rational B>0 (integer grades in applications), on the full real sphere q0(x)=Tr(x bar(x))/n=B let H_B(a)=E[q0(F_a(x))]. For one output embedding, the character in column j has exponents

    e_(j,0)=h+j(m-1),  e_(j,r)=h(r+1)-j for1<=r<m.
    w_j(B)=(mB)^T product_(r<m)e_(j,r)!/(m)_T,
    H_B(a)=sum_(j=0)^h w_j(B) q0(a_j).                            (1)

The exponent vectors are distinct. Independent complex phases kill every cross term, and the complex-sphere moment formula gives (1). Every other output embedding permutes the exponent coordinates, so the same rational w_j applies there. Thus (1) is the full field-output metric. Its positive rational weights and their bit lengths are acquired directly in polynomial time in n,h,T and written height, without an expanded physical dictionary.

Let kappa be any valid bound q0(F_a(x))<=kappa H_B(a) on the ENTIRE sphere, for all real coefficient vectors. Its optimal value is the explicit simplex maximum

    kappa_min=(m)_T max_(s_r>=0,sum s_r=1)
                       sum_(j=0)^h product_r s_r^(e_(j,r))/e_(j,r)!.
    kappa_min <= (m)_T/T! = binom(T+m-1,m-1).                     (2)

Indeed the field-output operator norm is the maximum of the row norms at its output embeddings, and each displayed sum is a subset of the multinomial expansion of(sum s_r)^T/T!. The finite rational upper bound is acquired; no polynomial-time algorithm for the exact maximum in (2) is asserted. Scaling B multiplies H_B by B^T and leaves kappa_min unchanged. The primitive integral Gram and its unit shell are B-independent only when the ACTUAL Gamma is held fixed. For an arbitrary separately conditioned bank that last hypothesis cannot be omitted.

## 2. Exact whole-source R-value module at h=1

First use the free source R and h=1. Since the value at1 is(1,1), its complete R-value module is

    V=R(1,1)+(0,D),  D=span_R{tau(Y(x))-Y(x):x in R}.
    D=2R,  Gamma_R=(1/2)[[1,1],[1,-1]] R^2.                      (3)

Here is a direct proof of the exact difference ideal. The ring R is Z[i][zeta] with minimal polynomial Z^m-i over E. Modulo2 this is a purely inseparable algebra, since m is a power of2. Its determinant norm obeys N_(K/E)(x)=x^m modulo2R. One way to verify this over the possibly nonreduced base Z[i]/2 is to extend to the finite free algebra containing a root zeta: Z^m-i becomes(Z-zeta)^m, and multiplication by x in the translated nilpotent basis is triangular with constant diagonal x(zeta). Its determinant is x(zeta)^m; faithful freeness descends the identity.

For a dyadic unit x, the identity tau(Y(x))/Y(x)=x^m/N_(K/E)(x) therefore gives tau Y-Y in2R_2. For a dyadic nonunit, v_pi(Y)=L v_pi(x)>=L>=n, so both Y and tau Y already lie in2R_2. Both are globally integral, so their difference is in2R. Conversely x=zeta gives N_(K/E)(zeta)=-i, zeta^m=i, and tau Y/Y=-1. The difference is-2Y(zeta), with Y(zeta) a root of unity. Hence D contains2R and (3) follows. The displayed Gamma follows from a+b inR and2b inR; equivalently a=(s+t)/2,b=(s-t)/2 with s,t inR.

For h=1, the two exponent lists are permutations of1,...,m, so their weights agree; call the common weight w_B. The ordinary Gram of H_B on the actual basis in (3) is(w_B/2) times the2n-dimensional identity. Thus its exact bilinear content is a0=w_B/2. In the free case the primitive unit shell consists exactly of the coefficient rows (zeta^k/2)(1,1) and (zeta^k/2)(1,-1), with the ordinary signs included by0<=k<2n. This explicitly shows that unit existence and a passing norm test are separate properties.

Now let I bar(I)=R be any canonical unitary ideal, with the complete whole-source R-integrality bank Gamma_I for the same two columns. At each rational prime choose a local norm-one generator b with I_p=bR_p. Its character factors Y(b),tau(Y(b)) also have product with their conjugates equal to1. Diagonal coefficient transport therefore identifies Gamma_I,p with Gamma_R,p isometrically for the equal-weight H_B. Consequently the exact rational bilinear content on Gamma_I is again a0=w_B/2. This does NOT infer that Gamma_I has the same global unit shell as Gamma_R.

At the real flat point x=sqrt(B), both character values equal B^(L/2). The real coefficient row a=(1/2,1/2) has H_B(a)=w_B/2 and field-output norm B^L. It need not belong to Gamma_I: the reference bound quantifies over the entire real coefficient space. Therefore

    kappa*a0 >= B^L.                                           (4)

For every integer B>=1, the strict primal unit gate kappa*a0<1 fails EXACTLY for this bank and natural metric, for EVERY canonical unitary I. More strongly, every nonzero actual coefficient has H_B>=a0 because H_B/a0 is integral, so no nonzero coefficient satisfies the sufficient strict-norm condition H_B<1/kappa. Merely searching a larger integral radius K>=1 cannot repair this particular norm criterion. This is not a proof that no relation vanishes on the actual first shell, and it does not concern other coefficient metrics or h>1.

## 3. The selected5 restrictions do not change this pure binary bank in a large range

Let S_t={x in I:x notin(2+i)I, x notin(2-i)I, q0(x)=t modulo5}. This is the previously acquired two-unit source with one energy residue. It contains every original minimum with the matching grade label. At a place above5 the completion B5 is unramified of degree m. After the acquired norm-one chart, its source is a pair of independent units z,w with q0=Tr(zw)/m. Every unit z can be retained while solving q0=t: choose zw with the prescribed trace coordinate and one unused trace coordinate equal1. That element is a unit, and then w=(zw)/z is a unit. Thus all unit z are available for this H0-supported binary tag at the given output place. The same statement applies at the conjugate place.

Put Q=5^m-1 and E0=sum_(r=0)^(m-1)(r+1)5^r. On Teichmuller units the h+1 columns have exponents E0(h+4j) moduloQ. The identity

    4E0=m5^m-Q/4,  gcd(Q,m-Q/4) divides4m                     (5)

shows that the order of their successive exponent difference is at least Q/(4m). Whenever h<Q/(4m), all these residue characters are distinct. Their joint B5-value span is B5^(h+1): finite Fourier orthogonality over the prime-to5 Teichmuller group gives the coordinate idempotents, or equivalently the inherited residue-character partition algorithm inserts the singleton indicators. The exponentially large group is used in the proof, not enumerated by the algorithm.

Restore the known chart factors at both output places. The complete local R-value module is the FULL natural column lattice, both for S_t and for the whole ideal. Away5, S_t is dense in I_p by CRT. Hence the complete R-value modules and their R-integrality duals agree globally. Thus for this PURE binary bank and this explicit degree range, the actual Gamma is independent of t and of the two-unit restriction. In particular h=1 satisfies the bound for every n>=8, so (3)-(4) extend unchanged to every S_t. Every fixed polynomial h eventually satisfies the range, but the displayed finite inequality is the hypothesis. Additional energy powers, ordinary scalar mixtures involving both local components, other residue primes or dyadic word cuts are not silently included.

## 4. Acquisition, remaining calculation and source scope

Complete whole-source R-value acquisition is polynomial in n,h,T and original height by the pinned deterministic nonnegative-character theorem. The selected5 module can either use the explicit equality just proved or the inherited paired acquisition. Ordinary basis conversion, Gram/content computation and the primary unit-shell test all have the paid dimensions and fixed original-height exponent. The native homogeneous equation reader has at most h*m Gaussian-line proposals and is already proved in [PRIMAL_INTEGRAL_CONTENT_AND_SINGLE_FIELD_EQUATION_READOUT](PRIMAL_INTEGRAL_CONTENT_AND_SINGLE_FIELD_EQUATION_READOUT.md), reviewed private precursor SHA256 0c69ee51e9186d952b6cdc3c41bf8ca05dc30dac747fc40ca2ba4fdf72aa1778. No root-selection probability is introduced.

For growing h, (1)-(2) give a concrete acquired natural Gram and Section3 removes the proposed selected5 arithmetic amplification in the stated range. The remaining calculation is the actual complete ALL-PRIME coefficient lattice and its short-vector spectrum relative to these unequal weights, not a scalar-trace substitute or the already excluded complete joint-label gate. No unit existence, new high-minimum success family, larger-radius primary theorem or universal single-equation failure is asserted here. The exact h=1 result is a fully computed dense degree-Theta(n^2) control on arbitrary canonical unitary input.

Operative priors are the published [PAIRED_DIVIDED_POWER_PROFILE_TRANSFER_AND_CONDITIONAL_ORDINARY_BANKS](PAIRED_DIVIDED_POWER_PROFILE_TRANSFER_AND_CONDITIONAL_ORDINARY_BANKS.md), [TWO_UNIT_SOURCE_MIXED_CHARACTER_BANKS_AND_FIRST_SHELL_COVERAGE](TWO_UNIT_SOURCE_MIXED_CHARACTER_BANKS_AND_FIRST_SHELL_COVERAGE.md), [ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING](ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md), and the exact deterministic character source [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) at immutable commit b38bf819e05c667348b3c0bf98699c979a5eb679 (SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b). Their acquisition and primary contracts are credited. Exact source hashes and retained/fresh read scope are recorded separately. The natural Gram, exact2R difference ideal and selected5 singleton-character calculation are proved above.
