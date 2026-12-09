# Dyadic power collapse of local semilinear recurrences

Analytical note, 2026-12-09. Root proposed the fixed-rank extension of the unary power calculation; the Socratic peer supplied the characteristic-factor proof, including repeated and coalescing roots. All four FULL private saved-copy reviews through (6), Sections 1–5: PASS. This structural version retains the proof and input-only power preparation; the separate unknown-prime recovery corollary remains unpublished and is not used here. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Exact scope and statement

Let K=Q(zeta_(2n)) have dyadic degree n>=8, let R=O_K, and put sigma(zeta)=zeta^5, E=Q(i), f=n/2. Let L be a projective R-lattice of fixed rank r. Give an integral sigma-semilinear map A:L->L that is invertible over Q. Its written entries may have arbitrary binary height. A supplied rational invariant positive source Gram is used only to interpret energy-cap preservation in Section 4.

Call an odd prime P eligible when sigma P=P and A is invertible on L/PL. At such a prime, K_P/Q_p is unramified of degree f, its fixed field under sigma is Q_p, and the fixed ring modulo P^v is Z_p/p^v. Indeed the cyclic decomposition group contains <5>, of maximal possible order f in (Z/2nZ)^*. It therefore equals <5>; its rational prime p has p=5 mod 8. This assertion concerns only these eligible primes, not arbitrary split primes.

For an integer k>=1 define

    K0=2^floor(log_2 k),       L0=min(f,4K0).                 (1)

Here L0 is a power of two dividing f. Suppose x in L and, at any eligible P and any v>=1, some monic h in (Z_p/p^v)[T] of degree at most k satisfies h(A)x=0 modulo P^v L. Then there exists a monic g in (Z_p/p^v)[U] of degree at most r such that

    g(A^L0)x=0 modulo P^v L.                                (2)

The prime and its full depth are preserved. The same input-only exponent L0 works simultaneously at every prime in a witnessed product. A zero x modulo P^v causes no exception: any monic g of positive degree may be used there. No h, g, prime, root or occupied vector has to be acquired to form A^L0.

## 2. The monodromy polynomial and the active characteristic factor

Write A=D sigma in a K-basis and set C=A^f, a K-linear map of dimension r. The characteristic polynomial of A as an E-linear map is

    chi_A(T)=det_K(T^f I_r-C).                               (3)

For completeness, after extending E to an algebraic closure, K splits into f factors and A cyclically moves the resulting r-dimensional blocks by invertible matrices. Eliminating f-1 blocks gives the displayed block-cycle determinant. Also sigma(C) is conjugate to C, so the coefficients of det_K(U I_r-C) lie in E. They are integral: C preserves the ordinary lattice L, and each of its K-characteristic roots is an algebraic integer. At an eligible P these coefficients lie in Z_p, and every root c_j of this degree-r polynomial is a p-adic unit. Count the c_j with their algebraic multiplicities. Formula (3) holds over Q_p as well.

Choose any Z_p lift of h. Factor chi_A modulo p into monic irreducibles. Let the ACTIVE factors be those dividing h modulo p, taking their ENTIRE multiplicities from chi_A. Hensel factorization gives monic H,J in Z_p[T] with chi_A=HJ, with coprime reductions, and with H containing exactly the active factors. The resulting polynomial projectors split the free Z_p-lattice L_P into H and J summands. Their restrictions have characteristic polynomials H and J: this follows after scalar extension from the generalized eigenspace decomposition, including multiplicities.

On the J summand, h(A) is invertible over Z_p because its reduction has no common characteristic root. Thus h(A)x=0 modulo p^v implies that the J-component of x is zero modulo p^v. On the H summand, H(A)=0 exactly by Cayley–Hamilton. If there are no active factors, x is zero modulo p^v and (2) is immediate. These statements require neither semisimplicity nor an etale monodromy polynomial.

## 3. A degree-r polynomial after powering, including multiplicities

Work in a finite Galois splitting extension of Q_p. The roots of chi_A above a fixed monodromy root c_j are the f distinct roots alpha of alpha^f=c_j, each with the multiplicity of c_j. They are distinct because p is odd and f is dyadic. Call such a root active when its reduction is a root of h modulo p. Every active residual root has degree d<=k over F_p.

If alpha and beta are active roots above the SAME c_j, their ratio is an f-th root of unity. Reduction is injective on this group because its order is prime to p, even if the splitting extension is ramified. Their residual ratio belongs to F_(p^lcm(d_alpha,d_beta)). For p=5 mod 8 and every positive integer d,

    v_2(p^d-1)=2+v_2(d).                                    (4)

Consequently the order of alpha/beta divides 4K0, and also divides f; it divides L0. All active roots over this c_j therefore have one common L0-th power y_j. This argument uses only the maximum 2-part of the two residual degrees, not their potentially much larger least common multiple.

For every c_j having at least one active root, include U-y_j once for EACH occurrence of c_j in the monodromy characteristic polynomial. Set g(U) equal to their product. Its degree is at most r. The active-root predicate is invariant under the local Galois group, which permutes the monodromy roots and their multiplicities. The uniquely defined y_j for each active c_j is therefore permuted compatibly. Hence g has coefficients in Q_p; all its roots are integral, so g belongs to Z_p[U].

Each active root alpha of H occurs in g(T^L0) with at least its multiplicity in H. Indeed every occurrence of its monodromy root contributes a factor T^L0-y_j, and alpha is a simple root of that factor in characteristic zero (also p does not divide L0). If different monodromy roots produce the same y_j, multiplicities only increase. Thus

    H(T) divides g(T^L0) in Z_p[T],       deg g<=r.           (5)

Divisibility first follows in the splitting field from these multiplicities, then in Q_p[T]; monic polynomial division puts the quotient in Z_p[T]. It follows from the H/J decomposition that g(A^L0)x=0 modulo p^v. This proves (2) at the ORIGINAL precision. In particular no principal-unit phase or ramified-root list is enumerated, and no loss of v is hidden in division by a discriminant.

## 4. Input-only power preparation and witness preservation

Put U=A^L0 and E'=Fix(sigma^L0). Then U is an integral invertible sigma^L0-semilinear map on the same L, and

    [E':Q]=2L0<=8k.                                         (6)

Every old eligible P remains eligible for U. The coefficients of g lie in the old local fixed ring, hence also in the larger fixed ring for sigma^L0. Apply (2) independently at every prime power in any witnessed product. Its normalized ideal norm, each original prime-power depth, the original word x and its physical energy are unchanged; its recurrence degrees are now at most the FIXED number r. Every supplied cap on the same source and metric is therefore preserved for that word.

To price preparation explicitly, sigma^L0 and its fixed field are computed from the dyadic Galois action. Repeated squaring or multiplication of the original ordinary integer matrix forms A^L0; its entries have bit length O(L0(beta+log(nr))) after charging the written initial matrix. Since L0<=4k, this is polynomial in original height and k. The source lattice and any supplied rational invariant positive Gram are not changed. This preparation uses only the written input and k: it neither acquires a recurrence or occupied word nor invokes a recurrence-discovery or minimum-recovery theorem.

## 5. Prior credit and coverage boundary

The unpublished, unbundled manuscript research-audits/dyadic-single-row/ADELIC_BRACKETS_FOR_SIMULTANEOUS_CONGRUENCES.md (SHA256 3ce9e8029e89ca4d5c8bcf737119959001a79ec820e4cc777ad126ee33f33477), in its pure-sigma Casoratian passage, already proves that a characteristic-zero orbit relation of degree k lies in a fixed field of degree at most 8k by bounding dyadic eigenvalue orders. The unpublished, unbundled research-audits/dyadic-single-row/UNKNOWN_SCALARS_IN_MODULAR_SEMILINEAR_KERNELS.md (SHA256 ec02e0aec772715c4871043edf7beadb77b58b6fda5ff71923d4b85238775867) already powers a semilinear map to turn a supplied small-field eigenvalue into a fixed-field eigenvalue. These are historical attribution only, not operative proof dependencies. Sections 1–4 reproduce the complete structural argument: arbitrary fixed-rank monodromy, arbitrary prime-power depth, and a reduction to degree at most r. Hensel splitting and characteristic-polynomial identities are standard. No recurrence-discovery or minimum-recovery algorithm is asserted here.

The operation preserves a witnessed recurrence product; it does not produce that product or a map that captures a minimum. In particular an input-generated short-map bank's local invertibility guarantee is not recurrence coverage. Full-Gram E-linear operators that are not of the displayed sigma5-semilinear form are outside this power-collapse statement. No assertion about arbitrary tensor banks, capped value acquisition, random phases or a uniform successful relation is made.

All four FULL private saved-copy reviews through (6), Sections 1–5: PASS. All four FULL final repository-copy and exact README reviews: PASS.
