# Centered label kernels, arithmetic enrichment, and larger classical radii

Analytical audit, 9 December 2026. Root requested a concrete kernel test after the complete equation/recovery audit. This note derives the kernel, separates ordinary tensor scaling from actual arithmetic reacquisition, and gives an affordable larger-radius reader when an integer embedding is acquired. No mathematical program or experiment was used. Reviewed private precursor SHA256 9b83210cbc88f9f75a1eb901697b6c785137890d7f51ffed3cde35eea4379221. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.

## 1. The exact centered kernel

Use the actual ordinary coefficient lattice Gamma, primitive constant 1, positive rational metric H and full real evaluation bound kappa from the centered-label theorem. Let a=H(1), let t be its exact affine label center, and let G_D be the dual Schur Gram in an actual integral quotient basis. Put c=gcd_Q(all entries of G_D), B=G_D/c, and r=(kappa-1/a)/c. For an eligible original word x write its integer joint label lambda_x. Then

    K_t(x,y)=(lambda_x-t)^T B(lambda_y-t),
    K_t(x,x)<=r,              B integral positive, content(B)=1.       (1)

This is a positive semidefinite kernel on any source set. It is acquired symbolically from the written feature map, metric and center; its definition needs no list of capped words. Its pairing need not be integral: the center is rational. Its mixed difference is integral,

    K_t(x,y)-K_t(x,y')-K_t(x',y)+K_t(x',y')
       =(lambda_x-lambda_x')^T B(lambda_y-lambda_y') in Z.              (2)

Integrality of differences is sufficient for the existing affine integral-lattice decoder, which handles the rational target directly. It does not make the centered feature vectors themselves an integral lattice for a separate norm-one tensor call. Even in dimension one, B=1 and t=1/2 give K_t(0,0)=1/4.

## 2. What an ordinary tensor power actually preserves

Choose a written positive integer u with ut integral. Then z_x=u(lambda_x-t) is integral, and the ordinary ordered k-fold feature z_x tensor ... tensor z_x belongs to (Z^p)^(tensor k), with integral Gram B^(tensor k). Its kernel and diagonal are

    <z_x^(tensor k),z_y^(tensor k)>=(u^2 K_t(x,y))^k,
    ||z_x^(tensor k)||^2 <= (u^2 r)^k.                                (3)

The ambient tensor Gram still has content one. Indeed a Bezout integer combination of the entries of B equals one; its k-th power is an integer combination of the entries of B^(tensor k). Thus using this ambient lattice and only the certified diagonal bound cannot turn u^2 r>1 into a radius-one pass. For an integral center one can take u=1. This statement is about the displayed bound and ambient tensor module, not a lower bound on all actual feature values or on another acquired metric/module.

Whitening the real feature kernel is not a free arithmetic repair. A coordinate change transporting the ACTUAL lattice preserves its pairing ideal and norms. Declaring the whitened ambient coordinate lattice to be Z^d instead changes the arithmetic problem. Restricting to the actual same-variable value span, adjoining integer-valued divisions, taking a certified reference-identity quotient, or choosing a different positive Gram are genuine further operations; (3) does not analyze or exclude them. A compact tensor circuit does not by itself acquire their required lattice or inverse.

## 3. A positive arithmetic improvement in the same function space

Root's preservation lemma gives the useful exact alternative. Let Gamma_0 subset Gamma_1 be two full ordinary lattices in the SAME rational function space A on the SAME reference, with Gamma_i intersect Q*1=Z*1. Keep the same H and the same proved kappa. Reference identities have already been removed with original lifts. Then M_0=Gamma_0/Z*1 is a sublattice of M_1, so their integral duals satisfy D_1 subset D_0 in the same dual metric. If T is the acquired integer inclusion matrix, then

    G_(D_1)=T^T G_(D_0) T,
    c_1/c_0 is a positive integer,         R_0=kappa-1/a unchanged.    (4)

Every new Gram entry is an integer combination of old entries, proving the content assertion. In particular an old pass is preserved. The stronger acquired inclusion D_1 subset b D_0 gives c_1>=b^2 c_0. This is an exact normal-form membership test, not a consequence of a large index alone. The statement does not apply merely because a bank with more independent functions contains the old functions: then A and the Schur metric need not stay the same.

There is an independently checked positive example, now proved in the peer's same-variable integer-section note. On S=Z, put v=t^2 and retain tags (v,v^2), with reference 1<=|t|<=3 and its uniform mean. The complete even degree-four integer-valued lattice has basis 1,v,(v^2-v)/12. Its quotient dual Gram is (3/50)[[31,-38],[-38,49]], so c_0=3/50 while R_0=2. Same-variable tensor-square enrichment followed by COMPLETE degree-eight integer-valued reacquisition includes

    p_3(t)=t^2(t^2-1)(t^2-4)/360
          =binom(t+3,6)+binom(t+2,6).

Its three positive reference values are (0,0,1). Together with (v^2-v)/12 it supplies three integral indicator polynomials, so the actual restriction image becomes Z^3. The SAME reference mean now gives dual Gram 3(I+11^T), c_1=3 and unchanged R_0=2: a failed gate becomes passing. All original tags are retained and recovered. This example uses an explicitly acquired easy one-dimensional source/reference; its normalized minimum is one. It is not a new high-minimum or unrestricted coverage family. It directly refutes treating (3) as an obstruction to complete same-variable arithmetic reacquisition.

For a general original integer source of dimension N, products of degree-d_0 features through k have physical degree at most d_0 k. Their actual whole-source value lattice is acquired from at most binom(N+d_0 k,d_0 k) original Newton-simplex evaluations, followed by exact HNF/duality. Original written-height exponents stay fixed. At fixed d_0 and k=O(log N), this arithmetic is strict quasipolynomial. The actual retained feature rank and every reference-identity/metric computation are additionally charged. The general quantum decoder has time exp(O(log^2 p_k)) in the resulting dimension p_k; quasipolynomial p_k does not automatically preserve a log-squared exponent in N. None of these operations requires a capped-word list, but their computed content gain or passing reference is not automatically guaranteed.

## 4. A larger-radius classical reader with an acquired integer embedding

Suppose r>=0 and an integer matrix V with h rows is supplied and verified to have V^T V=B. Positive definiteness gives full column rank. To list every lambda in Z^p with (lambda-t)^T B(lambda-t)<=r, set y=Vt and let a be coordinatewise nearest-integer rounding of y, with fixed tie conventions. For any wanted z=Vlambda, each coordinate where z_i differs from a_i contributes at least 1/4 to ||z-y||^2. Also |z_i-a_i|<=sqrt(r)+1/2. Consequently every wanted point appears in the explicit menu

    z=a+e,   e in Z^h,   |support(e)|<=floor(4r),
    |e_i|<=floor(sqrt(r)+1/2).                                     (5)

Enumerate this menu, solve Vlambda=z exactly, and retain only integral lambda with the exact original radius test. Full column rank makes the solution unique when it exists. Normal forms or rational elimination and divisibility tests price ALL failed membership branches. At r=0 directly test the sole target; at r<1/4 only the rounded point can occur. Ties are included by the weak inequalities. Integer square comparisons compute the bounds without numerical approximation.

Writing L=floor(sqrt(r)+1/2) and K=min(h,floor(4r)), the number of trials is at most sum_(j=0)^K binom(h,j)(2L)^j. For r>=1/4 this is (h(2sqrt(r)+3))^O(r); there is one trial below that range. Each trial has polynomial written-bit cost in V,t,r. The numerical radius, ambient rows, integer embedding acquisition and every trial are charged. No factorization of a general integral Gram into such a V is assumed.

With retained complete quartic/cross-product tags, every accepted label has the previously proved at-most-2n physical inverse, including zero-coordinate strata; membership, nonzero status and original energy are then checked. If the reference contains a minimum, taking the least verified output returns a global minimum. There is no additional root selection. In particular h=poly(n) and r=O(log n), with the existing fixed original-height bounds, give strict exp(O(log^2 n))*poly(beta) classical readout. Thus the radius-one gate can be relaxed quantitatively on this acquired-embedding class, without first listing original cap words. This is a direct extension of primary Section26.3's radius-one rounding observation, not a uniform embedding supplier or a global exact-SVP claim.

## 5. Why the imported arbitrary-Gram quantum proof does not already give (5)

Primary Theorem26.1(a) is explicitly a complete list at absolute distance one in an integral Gram. I directly read its statement, all of Proposition27.1 and Corollary27.2, and their proofs. The decisive step is Proposition27.1 Step3: after approximating the rational target, 1-b(z_+,z_+) lies in [tau,1+tau), agrees modulo Z with the chosen positive vertical coefficient, and hence makes z_++e_0 an EXACT norm-one vector of an integral auxiliary lattice. Step4 recovers it as a rank-one unimodular summand through Theorem5.2.

Replacing 1 by an integer A>1 produces vectors of squared norm A, which need not be unimodular summands and are not promised outputs of Theorem5.2. Rescaling the original Gram by 1/r need not preserve integrality. Corollary27.2's small shifts only bridge 1-tau to 1; it is not a stated affordable cover of an arbitrarily larger ball. A polynomial cardinality bound for a fixed-radius shell or ball does not supply the missing acquisition algorithm. Therefore the arbitrary-integral-Gram radius-r analogue is NOT obtained from those written proof steps. This is a precise unresolved extension of that proof, not a proof that another quantum method cannot provide it.

## 6. Prior shell kernels and scope of the new composition

Primary Lemma28.1 already uses p_j(z)=z product_(1<=a<j)(z^2-a^2) on an unknown integral norm-j shell. Its positive-coefficient tensor blocks have shell Gram at least (2j-1)! times the identity. This proves a shell-mass bound without listing the shell. It does NOT acquire the shell span or make that positive tensor lattice integral of norm one after division by (2j-1)!. The tracked ROTATIONAL_SHELL_KERNEL_LIMIT gives explicit two-word failures of the signed normalized kernel away from the shell and scoped full-sphere PSD/rank restrictions. Those results do not exclude input-dependent same-variable arithmetic improvement such as (4).

SPHERICAL_MAXDET_GRAM_CORRECTION already acquires an exact inverse-moment Gram with the same pure-power diagonal and maximal determinant, without a sphere-point list. Its source/value module, extension factors, and later power-readout test are priced; it does not claim uniform power capture. COMPACT_TENSOR_GRAM_AND_COMPOSITION already prices repeated-factor kernels and signed small-Gram corrections and warns that powering an existing bound without new arithmetic/correction information does not improve it. These are substantive antecedents, not new constructions claimed by this note.

The new conclusions here are the explicit centered arithmetic-kernel accounting (1)--(3), its connection to the same-space improvement (4), and the fully priced radius-r extension (5) composed with the complete original tag inverse. They identify operations that can be computed without cap-word enumeration. Uniform acquisition of a favorable enriched bank/reference/metric, or of an affordable embedding with small enough r, remains unproved.

Exact review sources: [ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md](ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md) SHA256 dc0845fd25c7ebb3be457b274140f752fb592ad6ee7f58be859d73448b157c8e; [CENTERED_LABEL_DECODING_WITH_COMPLETE_ORIGINAL_QUARTIC_TAGS.md](CENTERED_LABEL_DECODING_WITH_COMPLETE_ORIGINAL_QUARTIC_TAGS.md) reviewed private precursor SHA256 9559b693329e24990fe121ef570015336e8ccbafdefc63e43d5f5d4986f91f6a; [SAME_VARIABLE_INTEGER_SECTION_TENSORS_AND_CENTERED_CONTENT_AMPLIFICATION.md](SAME_VARIABLE_INTEGER_SECTION_TENSORS_AND_CENTERED_CONTENT_AMPLIFICATION.md) reviewed private precursor SHA256 6292109a4ae58be0491878e657c1e705575406ce40c3685d4d9ea2d7f8a5b0c8; [ROTATIONAL_SHELL_KERNEL_LIMIT.md](ROTATIONAL_SHELL_KERNEL_LIMIT.md) SHA256 aac30d100c2855ddaf6c76e71c83162771339dc67d032ead3b252d78334a9453; [SPHERICAL_MAXDET_GRAM_CORRECTION.md](SPHERICAL_MAXDET_GRAM_CORRECTION.md) SHA256 768da20d0f8cec191b83f0013707a1ed083ffde049a34e79ec000e7639d8a052; [COMPACT_TENSOR_GRAM_AND_COMPOSITION.md](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md) SHA256 7c343bfbb79e93675523466e0543d700a8913d2c693d6a89b28599cf69486097. All three tracked kernel antecedents were freshly read in full. The primary is Anthropic, Galactic quasi-polynomial quantum algorithms for integral and module lattices, November2026, [pinned primary PDF](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) SHA256 7b71950d47bea41760b3e32908c7f90f470074d2d8e289c5daec01c139559b22, Sections26.1/26.3/27 and Lemma28.1 directly read for the stated contracts.

The full private proof and exhaustive publication deltas constitute the complete-content analytical review; no mathematical execution was used. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.
