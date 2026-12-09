# Complete value modules for sparse nonnegative multiplicative characters

Research audit, 2026-12-09. All four full working-copy analytical reviews through (8), Sections 1–5: PASS (author/results auditor, root, proof auditor, socratic peer); all four full final-copy saved reviews PASS. This generalizes the reviewed sparse quartic-power acquisition to distinct multiplicative characters with nonnegative Galois exponents. It retains the inherited Hadamard closure algorithm and acquires the actual global coefficient module in polynomial numerical-degree cost. No mathematical execution or benchmark accompanies this proof.

## 1. Input, actual ideal weights and output

Let K=Q(zeta_(2n)), n>=4 dyadic, O=Z[zeta_(2n)], and G=Gal(K/Q). Supply a nonzero fractional O-ideal I in an ordinary rational basis. For i=1,...,P give a distinct vector a_i=(a_(i,sigma))_(sigma in G) of NONNEGATIVE integers, and put

    chi_i(x)=product_(sigma in G) sigma(x)^a_(i,sigma),
    d_i=sum_sigma a_(i,sigma), D=max_i d_i,
    J_i=product_sigma sigma(I)^a_(i,sigma).                    (1)

The zero exponent vector defines the constant character1, also at x=0; other characters vanish there. Remove duplicates with their known coefficient map retained. Numerical D, not just exponent bit length, is charged. D=0 has P=1 and is immediate. For D>=1 acquire

    C=directsum_i J_i,
    V=span_O{(chi_1(x),...,chi_P(x)):x in I} subset C.           (2)

Output V and its bilinear O-dual of all integer-valued coefficient combinations. Known fractional column maps and dependency quotienting are allowed. Original beta includes I and supplied column data. No global principal generator of I is assumed.

## 2. Checked random calibration without dense expansion

Write x=sum_r X_r u_r in an ordinary Q-basis u_1,...,u_n of I. The forms sigma(x) give an invertible K-linear change of variables: the embedding matrix (sigma(u_r)) is nonsingular. Distinct a_i therefore give linearly independent polynomials chi_i over K, of total degree at most D. No expanded coefficient dictionary is needed.

Given r<P independent value rows, a nonzero K-linear functional annihilating their span gives a nonzero degree-at-most-D polynomial in a new word's integer coordinates. Sample those coordinates independently from {0,...,2D}. The elementary polynomial zero bound gives failure probability at most D/(2D+1)<1/2. Exact K-rank tests and resampling therefore acquire P independent ACTUAL value rows in fewer than 2P expected trials. Every failed row has the same a priori height bound. All sampled words have coordinates at most2D; character evaluation by powering has polynomial(n,P,D,beta) cost, including explicit output bits.

Let E be their O-row span. Exact normal forms give

    E subset V subset C, m=[C:E] in Z_(>0).                    (3)

The entries and log m have polynomial size in n,P,D,beta by bounded calibration coordinates, total character degrees and determinant height bounds in ordinary rank nP. The original-beta exponent is absolute; there is no n^D monomial expansion. If m=1, return V=C.

Factor m with the existing verified quantum interface. Primality/product checks and repeated correct-or-failure calls give zero-error expected polynomial cost. At each p|m use

    T=v_p(m)+1, p^(T-1) C_p subset E_p subset V_p.              (4)

Thus V_p modulo p^T C_p determines V_p; outside these primes V_p=C_p. All precisions have polynomial written size in numerical D and original beta.

## 3. Acquire an actual coherent local chart

For each p sample b uniformly from I/pI, using ordinary basis coordinates in {0,...,p-1}, and test

    p does not divide Norm((b) I^(-1)).                        (5)

The cofactor ideal is integral because b belongs to I; b=0 fails. Its integer norm is computed by ideal normal forms or the exact ratio |Norm(b)|/Norm(I). Test(5) is equivalent to b generating I at EVERY prime above p, so I_p=b O_p. No global principality follows.

Expected trial count is at most two. At p=2 the ring O/pO=O/pi^n, pi=1-zeta, has unit fraction1/2. At odd p every residue field has q=p^f congruent to1 modulo2n, hence q>=2n+1. There are at most n factors, so the unit fraction is at least1-n/q>1/2. The isomorphism I/pI with O/pO used in this probability is existential only; the exact norm test implements selection without a known generator. Every sampled b has polynomial height in beta,n,log p.

Now J_(i,p)=chi_i(b) O_p and

    (chi_i(bz))_i=diag(chi_i(b)) (chi_i(z))_i.                 (6)

Compute normalized values on O_p and transport this diagonal map afterward. Original valuations and denominators are never put in an exponential precision parameter. Precision(4) is relative to C_p.

## 4. Full finite-ring monoid and inherited module closure

A=O_p/p^T O_p is a product of truncated DVRs. At odd p factor X^n+1 modulo p and lift its coprime factors and CRT idempotents. At two use the unique factor with uniformizer pi and length nT. Automorphisms act explicitly on A, including permutations of factors. These presentations have expected polynomial bit cost in n,T,log p.

In each factor acquire unit generators: one lifted primitive residue-field element and elements1+pi^r b_s for an additive residue-field basis in every principal-unit layer. Put ones in other factors. Also adjoin its PARTIAL UNIFORMIZER, pi in that factor and ones elsewhere. These O(nT+n) elements generate the ENTIRE multiplicative monoid A. Every component is a uniformizer power times a unit, with zero represented by a high enough power. Nonunit strata and mixed zero components require no enumeration.

For residue size q, factor q-1 with the verified quantum interface and test random nonzero elements against its prime divisors. This certifies a primitive element. If q-1 has r distinct prime divisors, the primitive fraction is at least1/(r+1): the i-th distinct prime is at least i+1, and product(1-1/ell)>=product_(i=1)^r i/(i+1). Expected trials are polynomial in log q; F_2 needs no nontrivial generator. Finite-field factorizations, exact checks and every failed trial are charged.

For v(z)=(chi_i(z))_i, nonnegative exponents make the identity

    v(zz')=v(z) Hadamard v(z')                               (7)

valid on the whole ring, including zeros. Use the inherited unit-order algorithm: start with the A-row span of v(1), close under multiplication by every diagonal v(g), and compress by finite-ring module normal forms. Composition length over F_p is at most nPT, so at most nPT strict enlargements occur. At stabilization every monoid word occurs; conversely every adjoined row is an A-linear combination of actual values. Thus the result is exactly span_A{v(z):z in A}. Ordinary Z/p^T-module forms in nP coordinates, retaining multiplication by an O basis, avoid any PID claim about the product ring. Modular powering charges log(D+1), not a list of power factors. All scans and reductions cost polynomial(n,P,T,log p,log(D+1)) apart from polynomial input/output heights.

## 5. Global completeness, costs and scope

Transport by(6), take the inverse image in C_p, and intersect the finitely many conditions inside C. Equations(3)--(4) recover exactly V. The global I is dense in I_p, so the local modules are localizations of the ORIGINAL-word module, not an enlarged source. Acquire its bilinear O-dual, or first apply a supplied fractional column map. Nonfree ideals and all written denominators are retained.

The complete operation has zero-error expected quantum bit cost

    poly(n,P,D+1,beta),                                      (8)

with an absolute original-height exponent. Calibration, local-generator trials, index/residue-order factorizations, all false trials and normal forms are included. Randomness and quantum factorization are explicit operational ingredients; no unproved mathematical oracle is used. A bounded correct-or-failure contract follows by paying for repetitions. Numerical D remains charged; exponentially large binary exponents are not free. Original-height-dependent precision enters only polynomial work.

The theorem includes sparse powers of Phi=x^3 tau(x), tau(zeta)=zeta^(-3), and columns Phi(x)^a tau(Phi(x))^(d-a). Distinct a give distinct Galois exponent vectors because multiplication by3+tau is invertible over Q[G]: its character eigenvalues have absolute value at least2. Their physical degree is4d. This supplies coefficient acquisition only; the separate [binary homogeneous metric/readout theorem](BINARY_QUARTIC_TAG_HOMOGENEOUS_READOUT.md) justifies its own evaluation inequality and original-word recovery. Arbitrary affine observables or sums need not themselves be multiplicative. They are covered here only as supplied LINEAR images of a character bank, with its full written size charged.

Prior credit: [unit-order value modules](DYADIC_UNIT_ORDER_VALUE_MODULES.md) and its [independent audit](UNIT_ORDER_AND_TWO_LAYER_INDEPENDENT_AUDIT.md) give unit filtration, Hadamard closure and finite-length stopping. Their coupled-order nonunit problem is separate; here the normalized source is the full semilocal ring, so partial uniformizers acquire every stratum. The [sparse quartic-power proof](SPARSE_QUARTIC_POWER_MONOID_ACQUISITION.md) supplies this extension's unary specialization and generalized-Vandermonde calibration. The present proof replaces that calibration by checked random original rows and supplies the explicit norm-test local generator. [The Teichmuller digit value-module theorem](TEICHMULLER_DIGIT_VALUE_MODULES.md) gives an earlier complete unramified algorithm with different degree dependence. No geometric gain, passing coefficient vector or minimum-bearing family is inferred from(8) alone.

Review record: all four full working-copy analytical reviews through (8), Sections 1–5: PASS; all four full final-copy saved reviews PASS. Promotion changed only portable links, provenance and review metadata. No mathematical execution accompanies this proof.
