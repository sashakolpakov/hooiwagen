# A ternary Frobenius minor, complete line readout, and the fixed-prime gain bound

Analytical source, 2026-12-09. All four full final repository-copy reviews through (8), Sections 1--6: PASS (author/Socratic peer, root, proof auditor and results auditor). This packages an actual homogeneous correction unavailable in a binary tag bank, its small native-rank acquisition/readout, and the inherited finite-difference limit on amplification at one fixed odd prime. No growing certified radius or unrestricted solver is claimed. No mathematical execution is used.

## 1. Actual ideal and two written columns

Let K=Q(zeta_(2n)), n>=8 dyadic, O=Z[zeta], tau(zeta)=zeta^(-3), and W(x)=x^3 tau(x). Supply an actual fractional O-ideal I with q(x)=av_K(alpha x bar(x)), alpha totally positive, ordinary basis and original-word map. Fix an odd prime p congruent to3 or5 modulo8 and put sigma(zeta)=zeta^p. Then sigma has order n/2, and its fixed field E has ordinary degree two; E need not be Q(i).

Put J=I^3 tau(I), gamma=alpha^3 tau(alpha), and use the three formal taps Y_j=sigma^j W(x), j=0,1,2. The two columns and their ideal weights are

    m_0=Y_0^p Y_2, m_1=Y_1^(p+1), D=4(p+1),
    C_0=J^p sigma^2(J), C_1=sigma(J)^(p+1).             (1)

They are distinct physical nonnegative characters. Indeed their exponent difference on W is (1-sigma)(p-sigma), nonzero in the regular representation; multiplication by3+tau is invertible. Their complete actual value module and coefficient dual are therefore acquired by [nonnegative multiplicative-character acquisition](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) in zero-error expected quantum poly(n,p,beta) time. Native coefficient rank is two, although physical degree is D. All numerical p costs remain explicit.

The baseline coefficient module is M_0=C_0^(-1)m_0 directsum C_1^(-1)m_1. It evaluates integrally on every x in I. No global generator of I is assumed.

## 2. One genuine simultaneous division

At the rational prime p acquire one coherent semilocal generator b of I_p=b O_p, and set c=W(b). For x=bz, z in O_p, use normalized taps X_j=Y_j/sigma^j(c)=sigma^j W(z). Unramified Frobenius gives X_j^p congruent to X_(j+1) modulo p, at EVERY prime above p. Hence

    (X_0^p X_2-X_1^(p+1))/p is in O_p.                 (2)

This holds for all integral z, including excess-valuation words. For a locally primitive word it is the usual primitive-row congruence; normalization never assumes that every searched word is primitive. The coefficients of X_0^pX_2 and X_1^(p+1) form a local basis of M_0. Thus adjoining their divided difference enlarges M_0,p by exactly one copy of O_p/pO_p. Away from p keep M_0 unchanged. HNF in p^(-1)M_0/M_0 acquires the resulting global projective module M_1. Every evaluation of M_1 is integral at every prime, so M_1 is a submodule of the complete acquired coefficient dual.

The index is [M_1:M_0]=p^n, and for any unchanged archimedean coefficient metric their ambient normalized SQUARED determinant scales satisfy

    g(M_1)=p^(-1) g(M_0).                              (3)

This is a simultaneous two-column correction on three taps, not an assertion that a chosen coefficient is globally 1/p after discarding its ideal chart. The local coefficients and finite quotient have polynomial written height. It is the homogeneous Frobenius mechanism already used in the multiprime interpolation prior, specialized to a constant-size native bank.

## 3. An explicit certificate and complete original-line decoder

For a monomial product Y_j^a_j of total tag degree p+1 give it squared metric product_j (4a_j)!/sigma^j(gamma)^a_j. Restrict this diagonal metric to the two columns in(1). With h=alpha x bar(x), let u=(h^3 tau(h))^(1/4); av(u)<=q(x). The selected evaluation kernel is bounded by the full three-variable multinomial kernel. Therefore

    GM K(x) <= (3q(x))^D/D!.
    lambda (3B)^D < D!                                (4)

forces every polynomial in the first semistable coefficient term to vanish on the entire original B-ball. Here lambda is its normalized squared slope, for either M_1 or the complete acquired dual. Native rank two makes the inherited canonical-filtration call quasipolynomial in n, with polynomial numerical-p and original-height overhead. Comparison is exact by raising to the ordinary rank power; equality rejects. All correct-or-failure calls are charged. This is a sufficient test, not a proved useful radius.

For the ONE-step overmodule M_1, this diagonal metric leaves the first slope unchanged. Put g=GM(alpha)Norm(I)^(2/n), s_0=(4p)!4!g^(-D), and s_1=(4p+4)!g^(-D), the baseline coordinate scales. The first-coordinate intersection is unchanged, while the second projection lies in p^(-1)C_1^(-1). Every rank-one submodule with nonzero second projection has scale at least s_1/p^2>s_0, by contraction and ideal norm. Every full-rank submodule has scale at least sqrt(s_0 s_1)/p>s_0 by(3). The first coordinate ideal attains s_0, so lambda(M_1)=s_0=lambda(M_0). Thus the genuine enlargement(2) alone does not improve this gate. This observation concerns ONLY M_1 and the stated diagonal metric; complete saturation and other references remain separate.

Any nonzero returned form is F=c_0Y_0^pY_2+c_1Y_1^(p+1). If one coefficient is zero its nonzero physical zero locus is empty. Otherwise put t=sigma(W(x))/W(x). For nonzero x its equation is exactly

    t^p/sigma(t)=-c_0/c_1.                             (5)

The already-priced dominant-binomial reconstruction applies to p-sigma: its rational inverse on ideal valuations and embedding logarithms has operator norm at most1/(p-1). It gives at most2n possible t in K after prescribed-generator verification; its homogeneous kernel consists of roots of unity. All-value guards can be computed from the written nonzero right side b=-c_0/c_1 itself. Choose a rational B_0>=1 with B_0^(-1)<=|eta(b)|<=B_0 at every embedding, using denominator clearing and its nonzero integral field norm. Every solution has |log|eta(t)||<=log(B_0)/(p-1). Factoring b and inverting p-sigma on its closed prime support supplies the only possible ideal(t); reject nonintegral valuations. Its denominator, together with the displayed height bound, sets polynomial precision for guarded Fourier reconstruction of t bar(t). Verify the reconstructed field value and apply the prescribed-generator test, then verify(5) on every root phase. These steps charge false branches and recover ALL K-solutions, without an original preimage cap. The inverse matrices have polynomial bit size in n,log p and the written coefficient height. This is inherited dominant-binomial arithmetic, not a new root oracle.

For each t use the existing exact fractional quartic inverse to list delta with W(delta)=t, at most2n. Acquire ker_Q(sigma-delta). A nonzero kernel is one E-line, and these lines cover the physical zero locus exactly: delta=sigma(x)/x gives the forward direction, and commutation of W with sigma gives the converse. There are at most(2n)^2 proposed lines. Intersect with the ORIGINAL I, restrict its original metric, and optimize in ordinary dimension two. A requested affine class uses CVP when zero is absent and SVP when zero is present. Completed calls give minimum/empty-cap decision when(4) passed; the requested-class contract remains separate from global search. No full arbitrary-radius list is asserted.

## 4. Complete saturation at one odd prime has only constant divisor gain

Here is the general inherited finite-difference bound in the precise character-bank form needed above. Take ANY distinct nonnegative Galois characters chi_i of a common physical degree D on an actual fractional I. Write C_i=chi_i(I), M_base=directsum C_i^(-1)e_i. At an odd prime p normalize I_p=b O_p. Suppose F=sum c_i chi_i is integral on all actual I. Density makes its normalized physical polynomial integral on O_p.

In an ordinary integral basis, multivariate Newton differences show that D! times EVERY physical coefficient is integral. Indeed product binomial polynomials of total degree at most D have denominators dividing D!. The embedding-coordinate matrix has determinant a unit at p because the field is unramified there. Its inverse is integral as well. Changing to the independent embedding variables therefore preserves this coefficient bound. Distinct chi_i are distinct monomials in those variables, so

    c_i chi_i(b) in p^(-v_p(D!)) O_p for every i.       (6)

This includes all simultaneous integer-valued divisions, arbitrary support size and numerical exponents; no tensor expansion is required for the containment proof. It uses the original ideal chart, not a principal-ideal assumption. If M_p is the global module obtained by complete saturation only at p and retaining M_base elsewhere, then p^v M_p subset M_base with v=v_p(D!). For the SAME archimedean metric and minimum normalized squared slopes,

    lambda(M_p)>=p^(-2v) lambda(M_base),
    p^(2v/D)<=p^(2/(p-1)).                             (7)

For a fixed common homogeneous evaluation bound E_0 B^D this is an upper bound on the radius improvement attributable solely to p-saturation. It is not an absolute radius bound, not a comparison of different numerator metrics, and not a bound on arithmetic-restricted evaluations. Products/tensors must use their TOTAL physical degree D; their repeated single-prime divisions do not evade(6)--(7). A growing divisor-only gain needs growing prime support or a different mechanism. With several primes the corresponding product must be charged, along with their common-word decoder and any Frobenius substitution width.

## 5. A separately priced large-rank supplier

The existing ordinary polynomial-lattice/Gram-LLL operation supplies a different rank regime. Suppose an explicitly written homogeneous character support has native rank P, physical degree D, complete coefficient lattice M, and positive rational traced Gram G on its ordinary rank m=nP. Write delta=(det G)^(1/m), its ambient normalized squared determinant scale. Suppose a common evaluation bound on the written coefficient space is GM K(x)<=E_0 B^D. Ordinary rational-Gram LLL returns a nonzero f in M with the conservative bound

    q_M(f)<=2^m delta.
    2^m delta E_0 B^D<1                               (8)

is therefore a sufficient relation-acquisition gate. Indeed GM ||f||_eta^2<=q_M(f), Cauchy--Schwarz bounds the geometric mean of |f(x)|^2, and a nonzero integral field value has norm at least one. The check may use the actual returned q_M(f), which can be better than the displayed LLL guarantee. A declined check is not an exclusion certificate.

Normal forms, the explicit Gram and LLL have polynomial cost in their written rank/degree and ORIGINAL coefficient heights. The numerical multiplier2^m has only O(m) bits. This permits polynomial or quasipolynomial written P without invoking generic rank-P canonical filtration. Relative to the ambient determinant gate, the guaranteed radius loses only the factor2^(-m/D). Thus a supplied homogeneous module with logarithmic margin -log(delta E_0 B^D)>m log2 supplies a relation in this regime. No existence of that margin is asserted. The stronger first-slope test can still succeed when this ambient determinant condition fails.

Support selection is a SEPARATE cost. Enumerating all P-subsets of a degree-d dictionary costs its explicit combinatorial charge and is not quasipolynomial merely because LLL on each support is polynomial. In particular the old(d+2)^P enumeration is not a QP supplier for P=n^epsilon. The large-rank branch needs a supplied support or an acquired QP-size family of explicit support designs, with complete value acquisition and Grams priced per design. For physical variables, or variables of uniformly bounded physical degree, a standard s-variable degree box has P=(k+1)^s and physical degree O(sk), so increasing k there does not make D dominate nP. Common-factor padding or uncharged tensor multiplicities cannot be treated as free degree amplification.

## 6. Prior boundary and what this composition supplies

[Frobenius norm completion](../../FROBENIUS_NORM_COMPLETION.md) supplies coherent fractional-ideal Frobenius congruences and valuation reconstruction; [finite multiplier grids, Appendix A](FINITE_MULTIPLIER_GRID_TRANSFER.md) supplies the guarded dominant-binomial log/ideal/prescribed-generator interface. The separate unpublished workspace manuscript `research-audits/dyadic-single-row/MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md` is an antecedent for homogeneous Frobenius corrections, gluing and consecutive-tap readout; its two-fixed-prime width bound concerns materializing the full common-generator substitution range. It is unbundled prior credit, not a proof dependency here: the concrete correction, decoder and bounds used above are proved here or supplied by the linked sources. [The norm-jet arithmetic envelope](NORM_JET_SATURATION_ARITHMETIC_ENVELOPE.md) already uses physical Newton factorial denominators. [Zero-lock acquisition](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md) and [polynomial-relation acquisition](POLYNOMIAL_RELATION_ACQUISITION_CONTINUATION.md) already supply ordinary Gram-LLL certificate acquisition; (8) records its explicit rank/degree-margin contract. The character acquisition prices the COMPLETE two-column dual, not only(2). [The rotation-invariant quartic tag](../../ROTATION_INVARIANT_QUARTIC_TAG.md) supplies the exact all-value quartic inverse.

The useful composition is an explicit acquired correction beyond two tag variables, with a complete small-field decoder at constant native rank and a transparent physical-degree budget. It does NOT prove(4) at any prescribed multiple of the minimum or determinant scale. In particular it supplies no high-cap relation, no cap-preserving monoid closure, and no new global exact-SVP algorithm. All four full final repository-copy analytical reviews are PASS; no mathematical execution or implementation benchmark is asserted.
