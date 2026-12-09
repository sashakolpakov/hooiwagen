# Energy congruences preserve the full monomial value ideal of a dyadic annulus

Research audit, 2026-12-09. Root proposed the local unit-shell and filtered-value statements; proof auditor checked the finite-field blocks, lifting and global ideal consequence. All four full private and final repository-copy reviews by author/proof auditor, root, Socratic peer and results auditor PASS. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. Exact source and local claim

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, and I a nonzero fractional ideal. Supply a totally positive alpha with alpha I bar(I)=R, and use the ORIGINAL invariant energy q(x)=Tr_(K/Q)(alpha x bar(x))/n. This energy is integral on I: alpha x bar(x) belongs to R, and normalized trace on the cyclotomic integral power basis is its constant coefficient. For integer e>=0 put L=pi^e I, pi=1-zeta, and let C_e=L\pi L.

For every odd rational prime p and every b in Z_p,

    {x in I tensor Z_p:q(x)=b}
       contains a simultaneous local generator of I at all P over p. (1)

The same statement holds with I replaced by L at odd p, since pi is a unit there. This is a local shell assertion, not existence of a global word at the exact energy b.

## 2. Unit residues at every energy

Choose any semilocal generator v of I_p. Then eta=alpha v bar(v) is a unit of R_p fixed by conjugation. No norm-one generator is assumed. Modulo p the algebra R/pR is a product of finite fields, and conjugation permutes or fixes its factors. Write x=vz with all components of z nonzero.

A conjugate pair of degree-f factors contributes 2 Tr_(F_(p^f)/F_p)(eta_0 u w) to the unnormalized trace. Both u,w must be nonzero, but their weighted product can be any nonzero element. A fixed factor of degree2d contributes 2 Tr_(F_(p^d)/F_p)(eta_0 Norm(u)); the finite-field norm is onto F_(p^d)^*, so its weighted norm also ranges over every nonzero element. Conjugation is nontrivial on a fixed factor: p is unramified and its decomposition action on the residue field is faithful. The total of these real-block degrees is n/2.

If some real-block degree d is at least2, its trace maps nonzero elements onto every F_p value. Each trace fiber has p^(d-1)>1 elements, including a nonzero element even for trace zero. Set all other block products/norms to arbitrary nonzero values and use this block to attain the requested total. If all block degrees are1, there are n/2>=2 blocks. Every F_p value is a sum of two nonzero elements for p odd: choose the first outside{0,target}, and use the difference for the second. Further blocks can be fixed beforehand. The factor2/n is invertible modulo p. Therefore every desired energy residue is achieved with ALL source components nonzero.

At such a residue the derivative of q is nonzero. Its bilinear trace form on the etale algebra is nondegenerate, eta is a unit, and2/n is a unit. Equivalently, a direction supported on a nonzero component gives a nonzero trace functional. Choose an integral source direction where the derivative is a p-adic unit, and Hensel-lift its scalar coordinate while fixing the other coordinates. This reaches any exact b in Z_p and preserves all nonzero source residues, proving(1).

## 3. Congruence filtering and the exact global value ideal

Let M>=1 be an ODD integer and b an integer, and define the whole filtered source

    S={x in C_e:q(x)=b modulo M}.                         (2)

For every p dividing M, choose a generator from(1) with q=b, at precision v_p(M). At2 choose any generator of L. Ideal CRT gives an actual x in L satisfying all these finite conditions, so S is nonempty. To obtain a local generator at an arbitrary additional odd p, prescribe one there as well; if p divides M, use its already chosen unit-shell witness. The dyadic generator condition is preserved in all cases. Thus for every rational prime p there is some actual x in S generating L at ALL primes above p.

For every nonnegative integral Galois character A, of any written finite total degree m, it follows that

    span_R{chi_A(x):x in S}=chi_A(L).                    (3)

The forward containment is automatic. For the reverse containment use the simultaneous local generator just obtained; its character generates chi_A(L) at every output prime above that p. Equality at every p proves(3). Conjugate factors and unequal ideal valuations cause no problem because the generator is simultaneous.

For a GENERAL positive integer M the same conclusion holds PROVIDED S is nonempty, or a dyadic annular residue witness with q=b modulo2^v2(M) is supplied. Retain that witness at sufficiently high dyadic precision, and combine it by CRT with the odd unit-shell witnesses above. Nonemptiness itself supplies such a dyadic witness; no claim of an unconditional dyadic energy test is needed. When M is odd, the preceding argument supplies nonemptiness without any energy-shell premise.

## 4. Precision, cost and the capped-value consequence

The local proof needs only v_p(M) digits to impose the finite congruence, with polynomial extra precision for an original fractional chart. Its Hensel derivative is a unit, so no valuation-dependent inverse-depth loss is hidden. If representatives are desired, one may factor M with verified quantum integer factoring and decompose the unramified cyclotomic algebra by verified finite-field factorization. Trace preimages are linear algebra. A norm preimage in F_(q^2)/F_q can be found in expected constant many trials: write the extension using a trace-zero theta with theta^2=delta a nonsquare, sample u, and test whether (u^2-w)/delta is a square. For w!=0 at least (q-1)/2 choices work, by the count sum_u chi(u^2-w)=-1; this count follows from (u-v)(u+v)=w. Square-root extraction is degree-two finite-field factorization. Hensel and ideal CRT then use polynomial bit work in n, numerical e and original written input height, including b and log M. A supplied dyadic witness is additional written input in the even-M case; it is not searched for here.

Computing the VALUE IDEAL in(3) is simpler: acquire chi_A(L) directly by ideal products, in polynomial time in n, numerical e, numerical degree m and ORIGINAL written height. No factorization of M or enumeration of its residue classes is needed for that output. Numerical e and m are charged because explicit ideal-power heights may grow with them; the minimum-search annuli have e<n. No loop of length M, p^v_p(M), or an archimedean condition number is used.

For the [capped-monomial index notation](AFFINE_COSET_MONOMIAL_EIGENWORD_COFACTOR.md) E=V/chi_A(L), the whole energy-congruence-filtered source(2) therefore has E=R. Adding arbitrarily many compatible energy congruences, combined into one modulus, cannot provide the odd extra divisibility required by that single-monomial eigenword mechanism on a nonprincipal I. This is a whole congruence-source statement, NOT equality of the value ideals on an actual finite cap or exact global energy shell. Choosing M larger than a cap does not remove that distinction: the unbounded congruence source still includes higher-energy words.

The local hypothesis alpha I bar(I)=R is essential to the proof as stated. No analogous conclusion is asserted for the non-invariant isolated quadratic Q, arbitrary nonunimodular weights, joint sums, or genuine mixed coefficient modules. The statement does not acquire a minimum, an occupied cap, or odd capped divisibility. It identifies why energy congruences alone do not supply that specific arithmetic correction.

Prior credit: [CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE](CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE.md) proves completed energy surjectivity in its canonical setting, while the [affine-character acquisition notes](AFFINE_IDEAL_COSET_CHARACTER_VALUE_ACQUISITION.md) supply local-generator value ideals. The present claim additionally requires a simultaneous generator on every odd local energy shell and applies it to the unbounded congruence-filtered annulus. The block and lifting arguments needed for that distinction are reproduced above.

Review record: all four full private and final repository-copy reviews through (3), Sections1--4 PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniform capture claim is introduced.
