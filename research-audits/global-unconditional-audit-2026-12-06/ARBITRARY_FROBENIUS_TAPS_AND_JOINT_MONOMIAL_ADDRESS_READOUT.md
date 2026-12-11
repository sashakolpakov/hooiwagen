# Arbitrary Frobenius taps and joint monomial address readout

Alexander Kolpakov — Advent 2026

This note gives a complete finite-field reader for supplied equations at arbitrarily separated Frobenius taps. It replaces expansion to a polynomial of degree q raised to the largest tap by an acquired linearized system, a projected address list and a measured multiplicative fiber. All genuine roots are retained. Small projected ambiguity remains a measured condition, not a consequence of having a nonzero equation or a finite residue field.

## 1. Written input and exact output

Let q be a prime, F=F_(q^f) an explicitly represented finite field, and L a positive divisor of q^f-1. The unknown a is required to lie in the known subgroup

    mu_L={a in F*:a^L=1}.

The input consists of finitely many equations, each a written sum of terms

    c product_j (Frob^(t_j)(a))^(e_j),                 (1)

with c in F, integer taps t_j and integer exponents e_j in binary. Negative exponents are allowed because a is nonzero. Frob(a)=a^q. The input also specifies t joint monomial addresses M_1(a),...,M_t(a), each in the same format without its coefficient. The address list may be empty. Its acquisition or any portfolio of address lists is charged separately. Let beta include the full finite-field description, coefficients, supports and exponent/tap bit lengths.

There is a deterministic polynomial-bit preprocessing which either proves that there are no roots or computes two integers:

    W=q^kappa,     g=gcd(L,E_1,...,E_t),                (2)

where E_i is the exponent of M_i as a function on mu_L and kappa is an explicitly acquired F_q projection rank. It then lists every root of all supplied equations in mu_L in verified expected time

    poly(beta)+W poly(beta,g),                          (3)

with at most Wg candidate roots before the final filters. The polynomial exponents are absolute. Given a written numerical work budget, the processor may instead return an explicit oversized-ambiguity result before enumeration. Such a result is not an empty-root certificate. Both W and g are known before any address or multiplicative fiber is enumerated.

The only randomized algebraic import is standard verified finite-field factorization, polynomial in the explicit polynomial degree and field bit length. No discrete-logarithm computation is required. The construction uses the input support and exponent bits, not a dense representation of the high-degree substituted polynomial.

## 2. Monomial functions and Frobenius orbits

For any monomial in (1), reduce each tap modulo f and compute

    E=sum_j e_j q^(t_j mod f) modulo L.                 (4)

Then its value on mu_L is exactly a^E. Modular powering and integer reduction compute (4) in time polynomial in beta and log L; negative exponents cause no problem. In particular a numerically enormous tap or power is never expanded. If E=0, the monomial is the constant one and its coefficient is moved to the constant term. Combine equal terms exactly.

Multiplication by q permutes Z/LZ, and q^f=1 modulo L. Partition all nonconstant monomial exponents occurring in the equations OR addresses into their orbits under this permutation. Discover an orbit by at most f successive multiplications modulo L; choose a deterministic representative E_mu and record a shift j with E=q^j E_mu modulo L. The least positive period p_mu divides f and is acquired in the same process. There are at most as many orbits as written monomials, and the total discovery cost is polynomial in beta. This is an orbit calculation on the supplied exponents, not an enumeration of Z/LZ or F*.

Introduce one field variable z_mu for each such orbit. At every genuine root put z_mu=a^(E_mu). A term of exponent q^j E_mu becomes z_mu^(q^j), and the orbit stabilizer supplies

    z_mu^(q^p_mu)-z_mu=0.                              (5)

Thus every supplied equation, together with (5), is an AFFINE F_q-linear equation on the field variables z_mu. Coefficients in F act by F_q-linear multiplication. Build these maps in the written F_q basis of F: the Frobenius matrix comes from modular powering in the defining irreducible polynomial, and its powers can be composed or iterated through f steps. No integer of size q^max(t_j) is formed.

Solve the full affine system exactly as

    S=z_0+ker(A) contained in F^m,                      (6)

where m is the number of acquired orbits. If it is empty, every original root is excluded. The system is deliberately a relaxation: arbitrary points of S need not be monomial tuples of one a, and some may have zero coordinates. No such point is claimed to be an original word or a genuine root. Reduced equations that become vacuous are harmless; the computed projection rank reflects their loss of information.

## 3. Project only the requested joint address

Each requested M_i is either the constant one or a Frobenius power of one z_mu. Consequently the joint address map on S is affine F_q-linear. Compute its image

    P(S)=v_0+V contained in F^t,
    kappa=dim_(F_q)(V).                                (7)

Gaussian elimination gives v_0 and an independent F_q basis of V. The image has exactly W=q^kappa elements, independently of the dimension of the unprojected solution space in (6). Enumerate those W labels using their basis coordinates. A label with any zero component is rejected, since genuine monomials of a nonzero a never vanish. No lift of the label to a full feature tuple is needed.

All equations are processed jointly before this projection. Adding their Frobenius conjugates alone supplies no unpriced extra information: those are already consequences of the F_q-linear system. Additional multiplied equations or extra input constraints can be used, but their generation and support must be charged. The method asserts no automatic smallness of kappa from the number of taps, polynomial degree or formal nonvanishing alone.

## 4. Classical inversion of every proposed address

Compute extended-gcd coefficients once, satisfying

    u_0 L+sum_i u_i E_i=g.                              (8)

Their bit lengths are polynomial in the written integer data. For a nonzero proposed label v=(v_i), define w=product_i v_i^(u_i) by binary field powering, using inverses for negative exponents. Every genuine preimage must satisfy

    a^g=w.                                             (9)

First test w^(L/g)=1. If it fails, the label has no preimage in mu_L. If it passes, X^g-w has exactly g distinct roots in F, all in mu_L. Indeed g divides L and hence q^f-1, so the power map on the cyclic group mu_L has image mu_(L/g) and kernel of size g. Its derivative gX^(g-1) is nonzero in characteristic q. Alternatively, for every root of (9), a^L=w^(L/g)=1, and the cyclic-group argument proves that all g roots occur in F.

Factor this degree-g polynomial and retain precisely those roots satisfying every address equality a^(E_i)=v_i and every original supplied equation. These tests remove all relaxation ghosts and incompatible joint labels. If one root satisfies all address equalities, all its mu_g multiples do also, since g divides every E_i, but the original equations are still tested on every candidate. For g=1 this is just the directly computed candidate a=w. With no addresses, g=L and w=1; this correctly prices enumeration of the whole subgroup rather than claiming an inexpensive extraction.

Factorization can be verified by polynomial multiplication and the stated splitting/separability test. Failed random splitting is retried with its standard expected polynomial bound. Every false label and every false root is charged in (3). Distinct labels cannot produce the same surviving a, because its joint address is unique. Completeness follows by tracing any genuine root through its tuple in (6), its label in (7), identity (8), and the complete roots of (9).

## 5. An arbitrary odd-lag control

First take L=q^f-1, f even, and gcd(r,f)=1. The single address

    M(a)=a Frob^r(a)=a^(1+q^r)

has multiplicative kernel of size q+1, independently of the magnitude of r. To prove this, let d divide both q^f-1 and q^r+1. Since gcd(2r,f)=2, Bezout exponents give q^2=1 modulo d. The integer r is odd, so q^r=q modulo d and d divides q+1. Conversely q+1 divides both displayed integers. If a supplied equation fixes this address to a nonzero value, its projected dimension is zero and the reader handles at most q+1 inverses; an inconsistent stabilizer or image test rejects it.

For the actual dyadic quotient reader there is a stronger control. Let the current cyclotomic degree be d>=8, and let q be a reading prime whose Frobenius sigma has order f=d/2. The order-two automorphism tau lies in this cyclic group and equals sigma^(f/2). A true quotient a=x/tau(x) is a unit at the reading place and obeys

    a^(q^(f/2)+1)=1.

Use L=q^(f/2)+1 in the entire algorithm. Here f is dyadic and at least four. For every odd lag r, gcd(r,f)=1, and

    gcd(q^(f/2)+1,1+q^r)=2.                            (10)

Indeed the previous gcd is q+1, while f/2 is even and q is odd, so gcd(q+1,q^(f/2)+1)=gcd(q+1,2)=2. A fixed odd-lag product therefore has at most TWO inverses in the actual quotient subgroup, even when r is far from zero modulo f. The f=2 endpoint is excluded from (10) and uses its exact gcd instead. This control does not assert that the supplied equations force such an address value or a small projected address set.

## 6. Composition with an original-word residue lift

The finite-field theorem applies directly after reducing acquired equations for a quotient a=x/tau(x) at an unramified reading place. At fixed cofactor cutoff c, the prescribed-norm processor chooses q>max(k,c^4) with maximal cyclic Frobenius order, normalizes coefficients locally and uses two dyadic trials. At that place a is a unit and lies in the subgroup in (10). The present reader replaces only the dense univariate specialization/root-list step. The interpolation module, known Hermitian profile and equation-retention proof are unchanged and remain separately priced.

General Galois taps can be represented by cyclic Frobenius powers and complex conjugation in the dyadic Galois group. When the supplied quotient profile gives a*bar(a)=h, the second coset is eliminated by bar(a)=h/a, producing known coefficients and Laurent monomials. This operation is performed in the residue field with binary powering and its actual support/field-arithmetic cost. It does not require constructing high physical-degree coefficients in characteristic zero. All involved h residues are units for a true quotient. If an input branch cannot supply the required local representation and profile, this particular composition is not asserted.

For every returned residue combine it with the current dyadic trial by exact CRT. The inherited rank-two module R+(2P A)^(-1)(X-r) has squared scale 1/sqrt(q)<c^(-2). Its canonical term supplies the unique field quotient for that residue or rejects the branch. Verify the original norm and tau equations, then use the exact half-field intersection and the inherited original-coordinate height refresh. Terminal generators and all root-of-unity phases are retained. Thus every protected original word survives on the successful event; finite-field relaxation points never substitute for an original word.

More generally the theorem composes with any explicitly priced sound original residue lift, such as the quartic-value affine completion. If one lift costs C_lift and returns a charged finite list, the total cost is at most poly(beta)+W poly(beta,g)+Wg C_lift, with the lift's output cost included. Its failure probability is amplified over all at most Wg calls. The finite-field list itself has verified expected classical cost.

For the strict quasipolynomial application, it suffices that the acquired equation/address description and field degree have size at most exp(O(log^2(2n))) poly(beta_original), with an absolute polynomial exponent, that kappa log q+log g=O(log^2(2n)), and that the inherited lift has its fixed-original-height quasipolynomial bound. A portfolio of address choices is multiplied into that cost. This explicitly charges acquisition of the equations as well as their written field computation. There is no bound exponential in the largest Frobenius tap. There is also no universal rank or address-kernel theorem: oversized measured ambiguity is reported honestly and does not certify an empty original cap.

## 7. Prior scope and frozen dependencies

The preceding [consecutive-tap reader](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md); its dense degree depends on the consecutive span. The [additive-shift reader](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/ARTIN_SCHREIER_READOUT_FOR_PHYSICAL_WINDOWS.md) uses a different extension and likewise charges its folded span. The projected multiplicative-address principle is developed in [projected multiplicative-address source](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/PROJECTED_DYADIC_CHARACTER_EQUATIONS_FOR_SHORTEST_WORDS.md). This note instead acquires an affine linearized relaxation of arbitrary nonlinear monomials over one residue field, projects it, and inverts each selected address by the classical gcd identity (8). It does not replace their equation-acquisition or original-retention hypotheses.

The specific quotient lift is the complete source [Prescribed norms from conjugate quotient boxes](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md), SHA256 6393a5e1ae28bdcd5fd1e2c8a4bda37de15686a2c7bdbf9d392da52ce5d3dcb8. Its fixed-rank canonical-filtration, exact ideal intersection, height-reset and terminal prescribed-generator contracts are imported with that scope. The orbit/stabilizer, projected-space and inverse-fiber proofs above supply the finite-field reader; the imported original lift retains the stated scope.
