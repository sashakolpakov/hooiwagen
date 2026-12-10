# Integral reading coupling and an exact binary value ideal

Analytical control, 10 December 2026. Root requested ACTUAL source-coupled coefficient arithmetic, distinct from integrality on every independent offset. This note gives an explicit, input-written rank-one perturbation on the free source whose complete coefficient lattice is strictly larger than the joint all-offset lattice. It proves no passing equation or new minimum family. The gain also occurs for the unperturbed bank; the perturbation preserves it.

## 1. A fixed integer reading and the exact answer

Let n=2^a>=8, K=Q(zeta_(2n)), R=Z[zeta], pi=1-zeta, m=n/2 and h=m+1. Put sigma(zeta)=zeta^5 and q0(z)=Tr_(K/Q)(z bar(z))/n. On the ACTUAL source R write x=sum_(j=0)^(n-1) x_j zeta^j and take the integral scalar reading

    ell(x)=x_1=Tr_(K/Q)(zeta^(-1)x)/n,
    A x=sigma(x)+2 ell(x).                                  (1)

Thus A-sigma has ordinary rational rank one, the single output offset coefficient is the root unit1, and the parameter value t=2ell(x) is prescribed by the source. No original minimum or local witness is supplied. Both readings x,Ax are explicitly Q-linear and integral on R.

For the repaired binary columns x^h and x(Ax)^m define

    D_A=span_R{ x[(Ax)^m-x^m]:x in R }.

We prove the EXACT equality

    D_A=pi^(2n+1) R.                                        (2)

Since ell(1)=0, the value at x=1 is (1,1). Subtracting x^h times this value from the value at any x gives (0,x[(Ax)^m-x^m]). With V_A defined as the R-span of ACTUAL paired values, the complete value module and its coefficient dual are

    V_A=R(1,1)+(0,D_A),
    Gamma_A={ (c_0,c_1):c_0+c_1 in R, c_1 in D_A^-1 }
           =R(1,0)+R pi^(-(2n+1))(-1,1).                   (3)

This is equality of the actual image and actual coefficient lattice, not a natural sublattice or saturation. In the orthogonal q0 product on K^2, R^2 has covolume1 and Gamma_A has covolume2^(-(2n+1)). Equivalently [Gamma_A:R^2]=2^(2n+1). The explicit divided relation pi^(-(2n+1))[X Y^m-X^h] is integral on the coupled source; no zero or smallness claim is made for it.

## 2. Exact valuation at the dyadic prime

Normalize the local valuation by v(pi)=1, so v(2)=n and the residue field is F_2. The elementary cyclotomic identities give

    v(sigma(pi)/pi-1)=3,
    sigma(u)-u in pi^4 R_2 for every u in R_2.               (4)

For the first, sigma(pi)/pi=1+zeta+zeta^2+zeta^3+zeta^4, and its difference from1 is zeta(1+zeta)(1+zeta^2), whose factors have valuations1 and2. For the second, every power-basis difference zeta^(5j)-zeta^j is divisible by zeta^4-1, of valuation4. These statements also hold after 2-adic completion.

Let x!=0 in R_2 and put d=v(x). The reading ell extends Z_2-linearly. Since pi^d R_2 is contained in 2^floor(d/n) R_2, one has

    v(2ell(x)) >= n(floor(d/n)+1)>d.

Thus v(Ax)=d. If d>=4, each term x(Ax)^m and x^h has valuation hd>=4h=2n+4, more than needed in (2).

If d=0, (4) gives Ax/x in 1+pi^4 R_2. For a unit 1+z with v(z)>=s, squaring gives the elementary lower bound min(2s,n+s) on the valuation of its difference from1. Repeatedly square a-2 times to obtain (Ax/x)^(m/2) in 1+pi^n R_2=1+2R_2. Write it as 1+2v_0. Then

    (Ax/x)^m-1=4v_0(v_0+1) in 4pi R_2,

because every residue in F_2 is0 or1. Its valuation is at least2n+1.

For d=1,2,3, write x=pi^d u with u a unit. Equation (4) gives sigma(x)/x in1+pi^3 R_2. The perturbation has relative valuation at least n-d>=5, so Ax/x is also in1+pi^3 R_2. Squaring a-1 times gives v((Ax/x)^m-1)>=3m: through the penultimate step the lower bound is3m/2=3n/4<n, so the recurrence above doubles that lower bound at every step. Therefore

    v(x[(Ax)^m-x^m]) >= dh+3m >= h+3m=2n+1.

This lower bound is attained by the actual word x=pi=1-zeta. Here ell(pi)=-1, and the relative correction -2/pi has valuation n-1>3. Thus v(Api/pi-1)=3 exactly. Every subsequent squaring before the last has current valuation below n, so its two terms have distinct valuations and the valuation doubles exactly. The final m-th-power difference has valuation3m, giving total h+3m=2n+1. This proves that the dyadic localization of D_A is exactly pi^(2n+1)R_2.

## 3. No odd prime divides the actual difference ideal

Fix an odd rational prime p. The algebra R/pR is a product of finite fields F_q, one for each prime P above p, all of degree f over F_p. The prime is unramified. The dyadic Galois group has exponent m and order n=2m, so f<=m and there are g=n/f>=2 factors. The reading ell modulo p is the sum of the component trace functionals

    (1/n) Tr_(F_q/F_p)(zeta_P^(-1) x_P).

Every component functional is nonzero and surjective: p does not divide n, zeta_P is a unit, and the trace pairing of a finite separable field extension is nondegenerate. We will choose residues satisfying ell(x)=0 modulo p; then Ax=sigma(x) modulo p.

First suppose sigma^-1(P)!=P. Set the source component at sigma^-1(P) to zero, so sigma(x)_P=0. If there are at least three factors, choose x_P to be any unit and use a third component to cancel the reading. Then the difference at P is -x_P^h, a unit. If there are exactly two factors, their degree is f=m>=4. Set the other component to zero and choose a nonzero element x_P in the kernel of its nonzero trace functional; that kernel has dimension m-1 over F_p. Again ell(x)=0 and the difference is a unit.

Now suppose sigma fixes P. Its order is m, so the cyclic decomposition group contains the subgroup generated by sigma and has order m; hence f=m, g=2, and sigma acts on F_(p^m) as a generator of its Galois group over F_p. The multiplicative map z->sigma(z)/z on nonzero residues has kernel F_p^*, and therefore image size (p^m-1)/(p-1)>m. Not every image element can be a root of Z^m-1. Choose a unit x_P for which (sigma(x_P)/x_P)^m!=1. Its difference x_P[sigma(x_P)^m-x_P^m] is a unit. Use the other component's surjective trace functional to arrange ell(x)=0 without changing x_P.

CRT lifts each prescribed residue tuple to an ACTUAL x in R. Only ell(x)=0 modulo p is needed; it need not vanish as an integer. Thus at every odd P some actual difference is a P-unit. Together with Section2 this proves (2). The primewise proof is not an algorithm that factors a large unknown integer.

## 4. What changes relative to independent offsets

Consider instead the joint source R direct-sum Z with X=x and Y=sigma(x)+t, and the SAME formal columns X^h,XY^m. Its complete coefficient lattice is exactly R^2. Indeed the joint difference-ideal theorem gives

    span_R{x[(sigma(x)+1)^m-sigma(x)^m]:x in R}=R.

Subtracting the actual t=0 and t=1 evaluations forces c_1 in R; the value (x,t)=(1,0) then forces c_0 in R. The reverse inclusion is immediate. Hence the prescribed graph t=2ell(x) has genuinely more coefficient divisibility than the independent-offset source, quantified exactly by (3). Independent-offset integrality cannot be substituted for graph arithmetic when testing this construction.

The unperturbed map A_0=sigma has the same difference ideal pi^(2n+1)R. The dyadic proof above works with the correction omitted and is again sharp at x=pi; the odd-prime choices above also remain valid. Thus (1) preserves this dyadic division rather than improving on the unperturbed bank. There is no odd-prime division gain in this particular control. The example does not establish what an arbitrary integral dual row, a nonprincipal source, or a different sparse bank can achieve.

All arithmetic is acquired in polynomial numerical n and original written bits: (1) is an explicit integer matrix, the downward two-reading closure has3h-1 columns, and (2)-(3) give the complete value ideal and coefficient basis using pi to an O(n) power. The published additive-translation theorem independently acquires the same ACTUAL module without a local oracle. No local source point used in the proof must be found by scanning numerical prime fields. The original finite field-ratio reader remains available, but this note proves neither a passing metric nor minimum retention of the divided relation.

## 5. Attribution and boundaries

Actual additive-source acquisition and projection-before-duality are inherited from [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 `1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811`, retained FULL and freshly reread in the current task. The joint comparison is the frozen repaired-bank note [repaired binary offset banks and correlated penalty slope bound](REPAIRED_BINARY_OFFSET_BANKS_AND_CORRELATED_PENALTY_SLOPE_BOUND.md), SHA256 `d4ce2fa94f22b9f2e3be2500a1a014af939ed49c879209f8899946266206d21e`, freshly FULL reviewed. The source-coupled binary acquisition and reader use the existing affine/perturbed-semilinear composition, SHA256 `d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a`, with its retained FULL review. The finite-ideal interpretation of power values uses the separately reviewed refinement SHA256 `f336ee141aecd04a6dd0d7ce7988cd9deb05bd908ac65a424f4b0bd4c2b57c34`.

The local sigma-fixed residue description is also consistent with the freshly read published [DYADIC_POWER_COLLAPSE_OF_LOCAL_RECURRENCES](DYADIC_POWER_COLLAPSE_OF_LOCAL_RECURRENCES.md), Section1; its recurrence theorem is not used here. A targeted prior search found related local power and value-module interfaces, not an algorithmic coverage theorem for this control. No novelty claim for cyclotomic valuations or local finite-field trace algebra is made. The example is free and its original minimum is already easy; it supplies a complete input-derived arithmetic distinction, not a new growing-minimum solver.

Related bundled sources: [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md), [sparse binary power ideals and torsion root refinements](SPARSE_BINARY_POWER_IDEALS_AND_TORSION_ROOT_REFINEMENTS.md).

Provenance: the reviewed private precursor has SHA256 `eedf66b4ff00192746893deaf0f89e80c38f284edfea1b630a628740843d3483`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
