# Complete sparse character value modules on affine ideal cosets

Analytical proof audit, 9 December 2026. All four full working-copy and final repository-copy reviews PASS. This extends the reviewed sparse nonnegative-character value algorithm to a supplied affine IDEAL coset. It acquires the whole-coset value module, not its capped value span, occupied residue classes, or a vanishing equation at a minimum. No mathematical execution is used.

## 1. Actual source, character bank and output

Let K=Q(zeta_(2n)), n>=4 dyadic, O=O_K, and G=Gal(K/Q). Supply r in K and a nonzero fractional O-ideal J in ordinary rational coordinates. The source is the actual nonempty coset

    C=r+J,       H=J+(r).                                      (1)

Here (r) is zero if r=0. The ideal H is acquired by integer normal forms. It is exactly the O-span of C: r belongs to C, and differences of C contain J. No global principal generator is assumed. A zero J, if allowed, is a separate singleton evaluation and does not use the full-rank argument below.

Supply P distinct nonnegative integer Galois exponent vectors a_i, of total degrees d_i<=D, and write

    chi_i(x)=product_(sigma in G) sigma(x)^a_(i,sigma),
    A_i=product_sigma sigma(H)^a_(i,sigma),
    A=directsum_i A_i,
    V_C=span_O{v(x):x in C},  v(x)=(chi_i(x))_i.                (2)

The zero exponent vector denotes the constant1, including at x=0. Remove duplicate vectors while retaining their known column map. Numerical D is charged; D=0 is the immediate constant bank. For D>=1 the output is V_C and its bilinear O-dual, exactly the coefficients c for which sum c_i chi_i(x) is integral for EVERY x in C. A supplied sparse matrix or other fractional linear output map may be applied before dualization only with the full written raw character list and map size/height charged. This does not silently acquire a compressed expansion of arbitrary circuits.

The original bit parameter beta includes J,r, all exponents and supplied output maps. Any original metric, cap and word map can be retained, but no geometric assertion is needed for the arithmetic theorem.

## 2. Checked calibration and the global stopping index

Let u_1,...,u_n be an ordinary integer basis of J. In x=r+sum X_j u_j, the n conjugate affine forms sigma(x) are an invertible affine change of variables over K, by nonsingularity of the embedding matrix. Distinct characters therefore remain linearly independent polynomials on the coset, of degree at most D. No dense polynomial expansion is used.

Given fewer than P independent actual value rows, choose a nonzero K-linear functional annihilating their span. Its value on the next word is a nonzero polynomial of degree at most D in the integer coordinates. Sampling X_j independently from {0,...,2D}, followed by an exact rank test, succeeds with probability greater than1/2. Thus fewer than2P expected trials acquire P independent ACTUAL rows. Every rejected row has the same polynomial height bound; evaluation by powering costs polynomial(n,P,D,beta).

Let E be their O-row span. Exact normal forms acquire the positive integer

    E subset V_C subset A,       m=[A:E].                     (3)

All these are full ordinary lattices of rank nP. The entries and log m have polynomial size in n,P,D,beta, by bounded calibration coordinates and determinant height bounds. The exponent on ORIGINAL beta is absolute. If m=1, V_C=A immediately.

Factor m with the existing verified quantum factorization interface. At every rational prime ell dividing m take T=v_ell(m)+1. Then ell^(T-1) A_ell subset E_ell subset (V_C)_ell, so the value module modulo ell^T A_ell determines its exact localization. Outside these primes (V_C)_ell=A_ell. In particular no work is required at a prime not dividing m even if it divides J H^(-1).

## 3. A checked generator inside the actual affine coset

At a selected ell, sample

    b=r+sum_j t_j u_j,       t_j uniform in {0,...,ell-1},
    accept iff b!=0 and ell does not divide N((b)H^(-1)).      (4)

The cofactor ideal is integral because b belongs to H. Its integer norm is computed by exact ideal arithmetic, or by |N(b)|/N(H). Acceptance is equivalent to b generating H at EVERY prime over ell. Every trial has polynomial height in beta,n,log ell.

To prove expected trial count at most two, fix a place P_ell over ell and compare h=v_(P_ell)(H)=min(v_(P_ell)(J),v_(P_ell)(r)). If v_(P_ell)(J)>h, every b in C has valuation h, so generation is automatic. If v_(P_ell)(J)=h, a uniform class in J/ell J gives a uniform normalized residue in O/P_ell. At ell=2 there is only one residue field F_2, giving success at least1/2. At odd ell, every residue field has cardinality q=ell^f>=2n+1; there are at most n factors, and the union bound gives failure at most n/q<1/2. The existential local generator used for this probability argument is not an algorithmic input: the norm test implements selection. The same estimates apply when some factors are forced and others free.

For an accepted b, C/b=1+J/b holds globally as an additive coset because b-r belongs to J. At the selected rational prime J/b is integral. Put s_Q=v_Q(JH^(-1))>=0 for Q over ell. The normalized local source is exactly

    C_ell/b = product_(Q|ell) S_Q,
    S_Q=O_Q if s_Q=0;  S_Q=1+Q^s_Q if s_Q>0.                (5)

A positive-depth coset has residue1 after division by b; a depth-zero coset is the entire local ring. Thus (5) is a multiplicative monoid containing1, though generally not an additive lattice or a Galois-stable set. Galois permutations of unequal depths do not affect character multiplicativity. Also chi_i(b) generates A_i locally, so diag(chi_i(b)) identifies the ambient A_ell with O_ell^P. This chart is only local, and b need not generate H globally.

## 4. Finite source generators and exact local closure

Work modulo ell^T O_ell. Acquire the product of truncated DVRs and its Galois action by the inherited finite-ring arithmetic. At odd ell use factorization of the cyclotomic polynomial, coprime Hensel lifts and CRT; at two there is one factor with uniformizer pi=1-zeta. At Q let e_Q=v_Q(ell) and L_Q=e_Q T. The only relevant depth is min(s_Q,L_Q), acquired by ideal normal forms or local membership tests. A depth at least L_Q gives the singleton1 in that factor, not a longer precision run.

For s_Q=0 use one certified residue-field unit generator, all principal-unit layer generators 1+pi_Q^j b_h for 1<=j<L_Q and an additive residue-field basis b_h, and a partial uniformizer pi_Q in this factor with ones in the others. These generate its entire multiplicative monoid, including zero. For 0<s_Q<L_Q use ONLY the principal-unit layer generators with s_Q<=j<L_Q. Induction through the unit filtration shows that they generate exactly 1+Q^s_Q modulo Q^L_Q. At s_Q>=L_Q no generator is needed. Every generator has ones at the other factors. The total count is O(nT+n).

Residue-field primitive generators are acquired by factoring q-1, then testing random candidates against its prime divisors. The primitive fraction is at least1/(1+omega(q-1)), so the expected number of certified trials is polynomial in log q. The verified quantum factorization interface, finite-field factorization, every failed trial and all matrix operations are charged. No residue set or group is enumerated.

For the normalized source monoid S of (5), every raw character satisfies v(zz')=v(z) Hadamard v(z'), including zero components. Start with the O_ell/ell^T row module generated by v(1), close under Hadamard multiplication by v(g) for all the acquired generators, and reduce after every enlargement. The ambient composition length is nPT, so at most nPT strict enlargements occur. Closure contains every monoid word, and every adjoined row is a linear combination of actual source values. Its output is exactly

    span_(O_ell/ell^T){v(z):z in S mod ell^T}.                (6)

Ordinary Z/ell^T module forms in nP coordinates, retaining multiplication by an O basis, suffice; no PID assertion for the product ring is made. Diagonal transport by chi_i(b) returns the value module relative to A_ell. Multiplicativity is used only after the actual affine source has been normalized to (5).

## 5. Global output and fixed-height cost

Take the inverse image of (6) in each A_ell, transport its local chart and intersect the resulting conditions inside A. The index bound in (3) proves that these conditions recover V_C exactly. The global coset r+J is dense in r+J_ell, so the local values are completions of ORIGINAL-word values. This does not substitute a larger domain. The full-rank initial module E makes their closure an ordinary finite-index module; no topological ambiguity remains.

The complete operation has zero-error expected quantum bit cost

    poly(n,P,D+1,beta),                                     (7)

with an absolute exponent on original beta. This includes affine calibration, all index and residue-order factorizations, the b samplers, finite-ring generators, modular closure, global intersections and dualization. Every T and log ell is bounded by the polynomial bit length of m. The local depths s_Q may depend on original valuations, but are truncated at L_Q, and their computation has polynomial bit cost. No quantity exponential in an original valuation is enumerated. Powers, ideal products and character outputs have polynomial height in numerical D and the written input. Large binary exponents are not free. Bounded correct-or-failure versions follow by charging repetitions; unfinished calls never certify a complete module.

For a FINITE acquired family C_j=r_j+J_j, run this operation on every member at the sum of their individual costs. Thus an input-derived quasipolynomial-size family with quasipolynomial structural parameters and polynomial original-height growth remains quasipolynomial. For example, a supplied ideal Q of polynomial or quasipolynomial norm gives exactly N(Q) cosets of I/QI by finite module normal forms, all of them acquired without knowing occupancy. A split prime of polynomial numerical size can be chosen in the progression1 modulo2n, and its degree-one prime ideal gives polynomially many branches. The prime-search and family enumeration costs must also be included.

This corollary supplies the WHOLE-coset value module on every named branch, not the module generated only by its through-cap points. It neither identifies occupied classes nor acquires their capped value span. A general additive hash preimage need not be an ideal coset; (5) does not apply to it without a separate proof. Likewise the Galois images of a whole coset are used only inside written characters, not as independent unknowns.

## 6. Relation to zero-lock and prior credit

The exact Schur/zero-lock processor may use these branch-specific coefficient lattices once a written evaluation bound supplies a strict cap-zero certificate. It then retains the original branch, cap and word map. Existing bounded-lift arguments price repeated quotient steps; quotienting a known-zero sublattice is different from freely saturating a nonzero integer-valued lattice. This theorem does not guarantee the first strict zero or its useful readout.

In particular an entire ideal coset is Zariski dense in the ordinary physical coordinate space. Membership alone cannot give a nonzero characteristic-zero physical polynomial that vanishes everywhere on that coset. Formal feature identities belong to the prior identity quotient. The arithmetic seed supplied here is stronger CONDITIONAL INTEGRALITY, not a hidden characteristic-zero equation and not information about an unknown minimum.

Prior credit: [nonnegative-character acquisition](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) supplies checked sparse calibration, whole-ideal ambient weights, the stopping-index argument, norm-test local generators and global patching. [Sparse quartic powers](SPARSE_QUARTIC_POWER_MONOID_ACQUISITION.md) supplies the full semilocal monoid specialization. [Dyadic unit-order modules](DYADIC_UNIT_ORDER_VALUE_MODULES.md) supplies Hadamard closure and finite-length stopping; [affine unit-norm scope](AFFINE_UNIT_NORM_ACTION_SCOPE.md) treats a related local affine norm image, not this complete arbitrary-character coset bank. [Integer-valued polynomial acquisition](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md) gives generic dense Newton acquisition. [Zero-lock acquisition](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md) and [sparse tensor dictionaries](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md) price conditional quotient closure after certified zeros. The present addition is the exact affine source normalization (5), its efficient actual-coset generator and full global composition. No new closure algorithm or uniform minimum supplier is claimed.

Review record: root, proof auditor, Socratic peer and results auditor each fully read both the working proof and final repository copy through (7), Sections 1–6, and returned PASS. The final freeze changes only factual review metadata; the mathematical body and portable links are unchanged. No mathematical execution is used.
