# Same-variable tensor enrichment can improve the centered-content gate

Analytical note, 9 December 2026. Socratic peer derived the actual degree-four example; root supplied the general central-binomial interpolation form. Proof and results auditors independently checked the example before this save. This is a constructive arithmetic amplification on a known integer section, not an unrestricted exact-SVP theorem. No mathematical program or numerical experiment was used. Reviewed private precursor SHA256 6292109a4ae58be0491878e657c1e705575406ce40c3685d4d9ea2d7f8a5b0c8. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.

## 1. Actual source, retained tags and reference

Use the actual ordinary source S=Z with coordinate t, and the finite reference T_B={t in Z:1<=|t|<=B}, for a numerical integer B>=1. The rotation-invariant quartic and Hermitian tags on the scalar section x=t*1 of a dyadic coefficient lattice R are W=t^4 and C=t^2. Write u=t^2. These complete scalar-section tags will be retained throughout. The reference and all its values are explicitly acquired; their cost is polynomial in numerical B, not merely log B.

For an integer d>=0 let G_d be the COMPLETE lattice of even rational polynomials of degree at most 2d that are integer-valued on ALL t in Z. Its reference image is the actual lattice

    Lambda_d={ (f(1),...,f(B)): f in G_d } subset Z^B.          (1)

The quotient by the kernel of restriction is retained with original polynomial lifts. It is not replaced by Z^B without proof. On this quotient use the same reference mean H(f)=B^(-1) sum_(j=1)^B f(j)^2; equivalently average over all 2B words in T_B. Constants have H(1)=1. Numerical degree, the actual restriction map, and the original polynomial heights are charged.

The raw span span_Q{1,u,u^2} has physical degree four. Its s-fold SAME-variable tensor span is exactly span_Q{u^j:0<=j<=2s}, since products of at most s exponents in {0,1,2} give every exponent from zero to 2s. Complete integer-value reacquisition in that span is G_(2s). This operation is distinct from retaining only products of an earlier integral coefficient basis.

## 2. Explicit integer-valued tensors give an exact restriction lattice

For k>=1 define

    p_k(t)=binom(t+k,2k)+binom(t+k-1,2k)
          = 2 t^2 product_(j=1)^(k-1)(t^2-j^2)/(2k)!.         (2)

The binomial polynomials are integer-valued at every integer, including negative integers. The product identity follows by combining the two consecutive binomial numerators. It proves that p_k is even of degree 2k. For positive integers j<k its value is zero, while p_k(k)=1.

Consequently the B polynomials 1,p_2,...,p_B have a lower triangular evaluation matrix on 1,...,B, with every diagonal entry one. Integer triangular elimination produces polynomials delta_1,...,delta_B, each integer-valued on all of Z, whose reference values are the standard coordinate vectors. For B=1 use only the constant. Thus

    Lambda_d=Z^B whenever d>=B.                              (3)

One inclusion uses integrality on the actual source; the other uses the explicit unimodular evaluation matrix. In particular the conclusion is an exact value-lattice calculation, not an assumption that a finite grid is the source. All raw even tag values on T_B have their exact integer interpolation identities in these delta coordinates. Retaining the original raw tag columns and these identities therefore preserves the complete tag readout.

Starting from the raw degree-four span, s>=ceil(B/2) tensor copies suffice for (3), with s>=1 understood. The physical degree is 4s. Only a univariate even coefficient space is stored, so its written dimension is 2s+1 before restriction, not the size of an ordered tensor. Integer-valuedness may also be acquired by ordinary Newton differences on a degree-4s integer simplex, which here is just 4s+1 points. It is never inferred from separately normalized tensor factors.

## 3. Recomputed Schur metric and primitive dual content

For B>=3, use the quotient basis delta_1,...,delta_(B-1), with the global constant 1. Its mean is the vector with every entry 1/B. Direct averaging gives

    S=(1/B)I_(B-1)-(1/B^2)11^T,
    S^(-1)=B(I_(B-1)+11^T),
    c=gcd_Q(entries of S^(-1))=B,
    kappa=B,     R_0=kappa-1/H(1)=B-1<c.                   (4)

The evaluation norm is B because the reference function space is the complete space R^B with mean-square metric. The off-diagonal entries of S^(-1) are B and its diagonal entries are 2B, proving the exact content. Thus the refined ordinary centered-content gate R_0<=c passes. For B=2 the quotient has dimension one, S=1/4 and c=4; kappa=2 and R_0=1 still pass. For B=1 the quotient is zero-dimensional and the single tag is read directly.

The normalized dual Gram in (4) is I+11^T, with the explicit integer factor [I;1^T]. Therefore this example can use the classical radius-one list procedure; no quantum subroutine is necessary. Its exact returned labels encode the known B scalar tag values, and raw quartic inversion returns the original scalar words up to the allowed roots. No random choice of a root or of a reference address is needed. This is finite-image interpolation with a proved actual integral restriction lattice, not a new method for finding a useful section on an arbitrary source.

## 4. An explicit failed gate becomes passing with the same reference

Take B=3. The complete initial even degree-four lattice is

    G_2=Z{1,u,p_2},       p_2=(u^2-u)/12.

Indeed f=a+b u+c u^2 has integer values at 0,1,2 only if a and b+c and 12c are integers. Conversely 12 divides t^2(t^2-1) for every integer t, proving sufficiency and this exact basis. Its actual evaluation matrix on 1,2,3 has rows (1,1,0),(1,4,1),(1,9,6), so its image has index ten in Z^3. No saturation is allowed at this stage.

In quotient basis u,p_2, their means are 14/3 and 7/3. The same uniform reference gives

    S=(1/9)[[98,76],[76,62]],
    S^(-1)=(3/50)[[31,-38],[-38,49]],
    c=3/50,         kappa=3,         R_0=2.                 (5)

Hence the initial gate fails. Now tensor the same raw span twice and reacquire G_4. It contains p_3=u(u-1)(u-4)/360, whose integrality follows from (2). Its reference values are (0,0,1). The polynomials delta_3=p_3, delta_2=p_2-6p_3 and delta_1=1-p_2+5p_3 have the three coordinate-vector values. Thus the ACTUAL restriction image is Z^3. Formula (4) gives c=3 while R_0 remains 2: the gate passes. The reference, its mean functional, and the dimension of its nonconstant function space have not changed. The change is the larger arithmetic image produced by new same-variable polynomials and exact integer-value reacquisition before restriction.

## 5. Costs, original-word interpretation and precise boundary

Equations (2)--(3), triangular integer elimination, rational quotient metrics and raw-value interpolation cost a fixed polynomial in numerical B,s and their written coefficient heights. Factorial denominators and binomial numerators have polynomial bit length in those numerical degrees. For polynomial B in n this is polynomial arithmetic work and retains a fixed exponent on original input height. If B is quasipolynomial, the explicit classical interpolation/readout still costs polynomial in B; invoking the general quantum decoder on dimension B is unnecessary and would not automatically preserve a log-squared exponent.

On the written coefficient lattice R with its canonical metric, the section Z*1 and its cap T_B are input-derived and contain the original shortest word 1. This supplies an elementary family in growing dyadic degree with no hidden minimum. Its normalized minimum is one; it is not a new high-minimum family. More generally the same algebra works on any explicitly acquired integer line with its original metric, but claiming a global SVP answer additionally requires that the line retain an original minimum. The displayed polynomials are integer-valued on that actual line; substituting an arbitrary lattice norm for t^2 would require a new integrality proof.

A reusable sufficient condition is therefore an acquired polynomial bank with integer values on its actual source whose restriction to a paid finite complete-tag reference admits a unimodular integral evaluation table. With the uniform reference mean, this forces (4) and complete tag recovery. Acquiring the finite reference or such a table on unrestricted inputs is not proved here. Conversely, the example disproves any general inference that failure of the unreacquired tensor-product content ratio must persist after same-variable arithmetic reacquisition and an exact reference quotient.

The ordinary centered decoder and raw-tag interfaces are retained in the linked companion [CENTERED_LABEL_DECODING_WITH_COMPLETE_ORIGINAL_QUARTIC_TAGS.md](CENTERED_LABEL_DECODING_WITH_COMPLETE_ORIGINAL_QUARTIC_TAGS.md), reviewed private precursor SHA256 9559b693329e24990fe121ef570015336e8ccbafdefc63e43d5f5d4986f91f6a. The finite-grid Lagrange metric calculation is an antecedent; the present proof instead computes when an ACTUAL whole-integer-source polynomial lattice acquires its full finite restriction image. Every arithmetic and metric assertion needed for this example is proved above.

## 6. Arithmetic enlargement in a fixed reference function space

Here is a general preservation statement for the intended same-variable operation. Let A be one fixed finite-dimensional rational function space on the same reference, containing the constant 1. Let Gamma_0 subset Gamma_1 be full ordinary lattices in A with Gamma_i intersect Q*1=Z*1. Supply the SAME positive rational coefficient metric H and the SAME proved full-space evaluation bound kappa. Exact reference identities have already been quotiented, with original lifts retained. In positive quotient dimension put M_i=Gamma_i/(Z*1) in A/Q*1. Their metric is the same Schur quotient of H, independently of the chosen integral sections.

The inclusion M_0 subset M_1 gives the opposite inclusion of integral dual lattices D_1=Hom_Z(M_1,Z) subset D_0=Hom_Z(M_0,Z), interpreted in the same rational dual space with its same dual metric. In acquired bases the inclusion has an integer matrix T, so

    G_(D_1)=T^T G_(D_0) T,
    c_1/c_0 is a positive integer,
    R_0=kappa-1/H(1) is unchanged.                          (6)

Indeed every entry of the first Gram matrix is an integer combination of entries of the second; hence its rational content is a positive integer multiple of c_0. Positivity excludes zero content. Consequently a passing centered-content gate remains passing under this arithmetic enlargement, and a failed one may improve, as in (5). If D_1 subset a D_0 for a positive integer a, the same proof gives c_1>=a^2 c_0; therefore a^2 c_0>=R_0 is a quantitative sufficient condition. This dual containment, equivalently a^(-1)M_0 subset M_1, is an exact lattice-membership test on the acquired quotient bases. A large index alone does not imply such a uniform containment or a strict content gain.

For tensor enrichment, (6) applies AFTER complete arithmetic reacquisition and an exact reference quotient only when both outputs have the same rational function space A, the old actual lattice maps into the new one, and the same H and evaluation bound are retained. It does not apply automatically when new independent functions are appended, the reference or metric changes, or an integral image is replaced by its saturation. The example has precisely the required common space R^3 of functions on its three actual tag values; only its arithmetic lattice changes. The zero-dimensional quotient is handled by direct constant-label readout.

The full private proof through (6), Sections 1--6, includes the preservation statement. Its five-section precursor SHA256 c991410995ea22af1950bf8c4b318b3ca6b08650e7d9a4f6e7af2b3763eeae78 is preserved privately; its mathematical Sections 1--5 remain here unchanged. No mathematical execution was used. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.
