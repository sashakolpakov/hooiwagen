# A whole-coset monomial eigenword has an explicitly bounded ideal cofactor

Analytical proof audit, 9 December 2026. Root proposed the affine and capped-value norm identities; proof auditor checked their value-ideal, orientation and cost statements. All four full private working-copy and final integrated repository-copy reviews PASS. No mathematical execution is used.

## 1. Written source and exact value ideal

Let K=Q(zeta_(2n)), with n>=2 dyadic, R=O_K, I a nonzero fractional ideal, Q a nonzero INTEGRAL ideal, and a in I. Supply the actual affine ideal coset C=a+QI. Put H=(a)+QI, its ideal span, so QI subset H subset I. For a nonnegative integral Galois character A=sum a_gamma gamma of augmentation m=sum a_gamma>1, put chi_A(x)=product gamma(x)^(a_gamma). Then

    span_R{chi_A(x):x in C}=chi_A(H).                     (1)

Indeed C is contained in H. At any rational prime p, a component with v_P(a)<v_P(QI) forces every source element to generate H_P; at the other components one can choose its residue to be a generator of (QI)_P=H_P. Simultaneous CRT gives a source element generating H at all primes over p. The character therefore generates chi_A(H) locally. Equality at every p proves(1), including a=0 and fractional I.

Thus for supplied c in K^*, the condition U(x)=c chi_A(x) in I for EVERY x in C is equivalent to

    (c)chi_A(H) subset I.                                (2)

Only this whole-source integrality condition is used. No parity or energy inequality is assumed.

## 2. Exact cofactor identity and bound

Suppose(2) holds and some nonzero x in C obeys U(x)=+/-x. Define the integral ideals D=(x)/H and K0=(c)chi_A(H)/I. Taking ideals in the eigen equation gives

    K0 chi_A(D)=(H/I)D,
    N(K0) N(D)^(m-1)=N(H/I).                             (3)

All field automorphisms preserve ideal norms. Since N(K0) is a positive integer,

    N((x)/I)=N(H/I)N(D)
        <=N(H/I)^[m/(m-1)]<=N(Q)^[m/(m-1)].              (4)

The last inequality uses Q subset H/I subset R. This is an explicit cofactor bound, not a bit-complexity lower bound. In particular m/(m-1)<=2; a portfolio restricted to NQ<=L can only produce eigenwords with original cofactor norm at most L^2. This holds for every choice of Q,a,A,c, including adaptive choices, without a probabilistic union bound. No assertion that all minima have larger cofactors is imported here.

## 3. Dyadic cosets on a nonprincipal ideal

If Q is supported only at the unique dyadic prime pi=1-zeta, then H/I is a power of pi. Equation(3) forces N(D) to be a power of2, so D too is a power of pi. Both are principal. Since (x)=I(H/I)D is principal, I must be principal.

Consequently no single nonnegative-character map, integral into I on an ENTIRE pure-dyadic ideal coset, has a nonzero eigenword there when I is nonprincipal. This includes the zero coset. For an integer e>=0, consider the annulus C=pi^eI\pi^(e+1)I. The residue field R/(pi) has two elements, so C is the unique nonzero coset of pi^e I modulo pi^(e+1)I. Here H=pi^eI and D=(x)/H has dyadic valuation zero. Equation(3) also forces D to be a dyadic power, so D=R and x actually generates pi^eI.

The conclusion concerns image integrality on the whole coset. The unknown occupied subset of that coset inside a cap can have a smaller value ideal and need not satisfy(1). Sums of characters can cancel their coefficient ideals; general nonlinear rules and mixed Q/tag terms are outside this proof.

## 4. Capped value ideals quantify the monomial escape

Continue with K,I,Q,a,C,H,A and m from Section1. Let S be any NONEMPTY subset of C consisting of nonzero words. It may be an unknown occupied cap or shell; the statement does not assume it has been enumerated. For a nonnegative integral Galois character A of augmentation m>1 define

    V=span_R{chi_A(x):x in S},  E=V/chi_A(H).              (5)

Because S is nonempty and its values are nonzero, V is a nonzero fractional ideal. Since S subset H, E is an integral ideal. Its norm measures the extra divisibility in the ACTUAL capped value ideal relative to the full-coset ideal chi_A(H). The full-coset equality is proved in Section1; it is not assumed for S. If the cap has no nonzero words, there is no eigenword to discuss.

Suppose c in K^* satisfies cV subset I, equivalently c chi_A(x) in I for every x in S. If an x in S also satisfies c chi_A(x)=+/-x, put D=(x)/H and K0=(c)V/I, both integral. Then

    K0 chi_A(D)=E(H/I)D,
    N(K0) N(D)^(m-1)=N(E)N(H/I),
    N(K0) N((x)/I)^(m-1)=N(E)N(H/I)^m.                 (6)

These are exact ideal and integer norm identities. They follow by substituting V=E chi_A(H) and the principal-ideal eigen equation; no density or capped-value acquisition is used.

Specialize to C=pi^e I\pi^(e+1)I, pi=1-zeta and integer e>=0, so H=pi^eI. The ideal D=(x)/H has dyadic valuation zero, and its norm is odd. Write J_odd for the factor of an integral ideal J supported away from the unique dyadic prime. Taking the odd part of(6) gives

    (K0)_odd chi_A(D)=E_odd D,
    N((K0)_odd) N(D)^(m-1)=N(E_odd)
         >=N(D)^(m-1).                                 (7)

Thus purely dyadic extra capped-value divisibility cannot supply an eigenword on a nonprincipal I: if E_odd=R, then N(D)=1, so (x)=pi^eI and I is principal. More quantitatively, every nonprincipal I eigenword in this annulus requires genuine ODD capped-value divisibility of norm at least N((x)/(pi^eI))^(m-1). This is stronger than merely observing that the full-annulus value ideal is insufficient.

For nonprincipal I, D is nontrivial, and every odd prime ideal has norm p^f with f the order of p modulo2n, hence p^f=1 modulo2n and N(P)>=2n+1. Therefore N(E_odd)>=(2n+1)^(m-1), a uniform numerical n,m target for this single-monomial architecture.

The same identity holds with any certified integral ideal E0 such that V subset E0 chi_A(H), PROVIDED the chosen coefficient satisfies c E0 chi_A(H) subset I: use K0=(c)E0 chi_A(H)/I in the proof. Hence an acquired sufficient cap-divisibility certificate for this monomial rule must itself pass the odd-index requirement. Exact acquisition of V is not necessary to state that obligation, but neither V nor such an adequate E0 is produced here.

## 5. Exact acquisition cost and inherited scope

Acquire H by ideal addition, chi_A(H) by conjugation and ideal products, and the full coefficient ideal I/chi_A(H) by inverse/product. For a written c, test(2) by HNF; any supplied eigenword is checked in original coordinates. These operations cost polynomially in n, numerical degree m, written support and ORIGINAL input length, with a fixed exponent on original height. Explicit ideal power heights are charged to numerical m, not only log m. Norms and the quantities in(3)--(4) have corresponding polynomial bit bounds; no ideal-class or prime-factor enumeration is needed.

For a finite supplied or independently acquired family, sum the acquisition costs and retain(4) with each actual N(H/I). Quasipolynomially many entries with quasipolynomial numerical degrees preserve that acquisition bound. Neither occupied cosets, successful coefficients, nor a minimum-bearing eigenword are thereby acquired. A large NQ can have short binary length, so this result does not rule out compact processing of large-index cosets.

If V or a certified E0 is supplied by a separately priced operation, all ideal products, quotients, norms, dyadic valuations and original checks above have polynomial cost in n, numerical m and their ORIGINAL written heights. Removing the unique dyadic factor requires only local valuation/HNF arithmetic, not general ideal factorization. This does not price acquisition of a capped value ideal or its occupied words. Compact large indices are permitted; their numerical norms are not loop lengths.

The statements apply to one nonnegative character with a scalar coefficient on the specified subset. They do not exclude joint sums, mixed Q/tag coefficients, or arithmetic constraints whose actual capped span supplies the required odd divisibility. They identify the precise arithmetic quantity that the cap-only monomial route would have to acquire. Section1's full-source value equality and Section2's whole-coset cofactor theorem are inputs to this refinement, not new capped acquisition claims.

Identity(1) is the rank-one specialization of the reviewed [nonnegative-character acquisition](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) and [affine ideal-coset character acquisition](AFFINE_IDEAL_COSET_CHARACTER_VALUE_ACQUISITION.md) operations; its proof is reproduced above. The implication here is the elementary eigenword norm identity(3) and its exact original-cofactor consequence. No general cap-value or nonlinear impossibility theorem is claimed.

Review record: root, proof auditor, Socratic peer and results auditor each fully read both private working proofs, the complete final integrated source through(7), Sections1–5, and the exact README integration, and returned PASS. Factual review status is frozen; the mathematical body and citations are unchanged. No mathematical execution is used.
