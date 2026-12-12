# Full-coordinate Veronese values and primitive original-line readout

Analytical composition, 10 December 2026. No mathematical program, experiment, test, build or numerical replay was used. Root proposed the full-coordinate construction; the proof auditor checked the complete value lattice, primitive marked line and exact reader. The Socratic peer treats the companion [compressed odd coordinate-power bank](COMPRESSED_ODD_POWER_TAGS_PRIMITIVITY_AND_PROJECTIVE_READOUT.md). This note does not claim a universally passing tensor metric.

## 1. Input and the composed operation

Let the original lattice have a written actual integer basis, so its words are z in Z^N, with positive rational squared norm q(z)=z^t G z. An embedding into other submitted coordinates is retained and charged. No original cyclotomic mark, freeness over a number ring, integrality of G, known minimum or supplied target word is required. Fix a numerical degree h>=1 and a dyadic field K=Q(zeta_(2n)), R=Z[zeta_(2n)], n>=4; this is an artificial scalar extension of the feature lattice, not a change in the original word set. Put

    P=binom(N+h-1,h),  Q=binom(N+h,h),
    Phi_h(z)=(z^alpha)_(alpha>=0, |alpha|=h) in Z^P,
    Lambda_h=span_Z{Phi_h(z):z in Z^N},
    Gamma_h=R Lambda_h subset K^P.                         (1)

Use raw monomial coordinates, with no factorial divisions or averaged symmetric-tensor convention. The operation below acquires Lambda_h exactly, proves that every primitive original word has a split rank-one R-tag, and decodes every supplied K-line that contains a nonzero actual tag. Thus the determinant-free marked-line processor applies to this full tensor bank even when its native rank P is large. It retains all degree-h mixed coordinates.

The interpolation operation is inherited from INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION, especially its higher-degree simplex section, and from CODE_SEPARATED_TENSOR_BLOCKS_AND_ORIGINAL_ENERGY_CAPTURE Section 3. The common-pivot monomials are inherited from ORIGINAL_FRAME_POWER_READOUT. The new composition uses the actual ordinary value lattice and the recently verified PRODUCT-small marked-line processor; it does not assert a new interpolation theorem.

## 2. Exact whole-source value lattice and its cost

Let T_h={beta in Z_(>=0)^N:|beta|<=h}. Evaluate Phi_h at all Q points of T_h and take the ordinary column HNF. This gives exactly Lambda_h, without saturation. Indeed the vector-valued Newton identity is

    Phi_h(z)=sum_(|alpha|<=h) binom(z,alpha) Delta^alpha Phi_h(0).
                                                               (2)

Every difference on the right is an integer combination of actual node values at beta<=alpha, all lying in T_h. Each binom(z,alpha)=product_i binom(z_i,alpha_i) is an integer for every z in Z^N, including negative coordinates. Consequently every source value lies in the node-generated lattice; the opposite containment is immediate. The node values have full rational rank P: a linear functional vanishing on them defines a degree-h homogeneous polynomial whose Newton differences all vanish, hence the zero polynomial. Obtain an actual nonsingular integer basis matrix V_h with Lambda_h=V_h Z^P. The zero node may be discarded. Tracking HNF transformations optionally retains integer combinations of the actual nodes; those combinations are not asserted to be individual values.

All entries of a node value have O(1+h log(h+1)) bits. Enumerating Q nodes, evaluating the P monomials, HNF, inverses and exact transport cost polynomial time in N,h,P,Q and the charged written heights. For example, determinant bounds give polynomial-in-P,h bit lengths for the HNF basis and its rational inverse. The field extension is the free marked lattice Gamma_h=V_h R^P, with ordinary basis zeta^a V_h e_j. Its mark is explicitly acquired. In particular the actual tensor index [Z^P:Lambda_h] is retained; replacing Lambda_h by Z^P would generally alter the arithmetic.

For h=log^{O(1)}(2N), log(P+Q)=O(h log(N+h)), so all these numerical counts are quasipolynomial in N. Taking n polynomial in N, or simply a fixed dyadic n, preserves that budget. Dependence on the original bit height has an absolute polynomial exponent. The value-lattice computation itself is independent of G; node words transported to the original submitted basis have only the paid basis height plus O(log(h+1)) coordinate bits. These are whole-source nodes, with no assertion that they lie in the original cap or shell.

## 3. Primitive original words give split marked lines

Every nonzero original minimum has primitive integer coordinates: z=k z' with |k|>=2 would give a shorter nonzero original word. More generally let z be any primitive integer vector. Acquire integers a_i with sum_i a_i z_i=1. The polynomial

    (sum_i a_i X_i)^h=sum_(|alpha|=h) c_alpha X^alpha

has integer monomial coefficients. Its linear functional ell on Z^P is integer on Lambda_h and satisfies ell(Phi_h(z))=1. Extend ell R-linearly to Gamma_h. It is a retraction of the inclusion R Phi_h(z) -> Gamma_h. Hence

    Gamma_h = R Phi_h(z) direct-sum ker(ell),
    Gamma_h intersect K Phi_h(z) = R Phi_h(z).            (3)

The second equality also follows directly: if a Phi_h(z) lies in Gamma_h, then a=ell(a Phi_h(z)) lies in R. This proves global saturation at every finite prime, not merely ordinary primitivity of selected monomials. The Bezout row is used to prove (3); constructing Gamma_h and running the processor do not require the unknown target or its row. There is no target-dependent coordinate transformation in the acquisition algorithm.

## 4. Exact projective original reader

Supply any nonzero vector w in K^P representing a candidate K-line; it need not generate a principal R-module or itself be a tag. First look for an index i with w_(h e_i)!=0. If none exists, reject: every nonzero original vector has a nonzero pure-power coordinate. For one such index define

    r_j=w_((h-1)e_i+e_j)/w_(h e_i),  1<=j<=N.           (4)

Require every r_j to lie in Q; in particular r_i=1. Test the complete set of P identities

    w_alpha=w_(h e_i) product_j r_j^(alpha_j),  |alpha|=h.
                                                               (5)

Reject any failed test. If they pass, clear denominators of r and divide by the integer coordinate gcd to obtain a primitive z_0 in Z^N. Then Kw=K Phi_h(z_0). Conversely, if this line contains Phi_h(z) for a nonzero integer z, its nonzero pure coordinate forces z_i!=0, (4) equals z_j/z_i, and all tests pass. Every integer vector with a nonzero tag in the line is in Q z_0, and the actual integer intersection is exactly Z z_0. Thus +/-z_0 are the shortest original words on the recovered direction; evaluate them in the original G and apply any written original membership/cap conditions. If a represented word was a true original minimum, the primitive reader returns that minimum up to sign.

The tests use the raw coordinates w=V_h w_basis if the line was returned in the acquired arithmetic basis. All arithmetic is exact over K, and the rationality test is an exact field-coordinate test. Factoring a degree-h polynomial, taking independent coordinate roots, or enumerating h^N phase choices is unnecessary. The ratio construction works for both even and odd h, including h=1; sign loss at even h has no effect on SVP. A supplied line costs polynomial time in n,N,h,P and its actual bit height. Integer gcd/HNF and the original-coordinate map complete the rank-one readout.

## 5. Integral tensor metrics and determinant-free processing

Suppose a positive integral marked bilinear metric b on the ACTUAL Gamma_h has been acquired, with the cyclotomic mark an isometry. In the normalized-trace convention, let b_sigma(v_sigma,v_sigma) be its local Hermitian squared values, over the n/2 complex places. The product-small marked-line theorem gives a sound list of at most P K-lines; on its completeness event it includes every nonzero v in Gamma_h satisfying

    product_sigma b_sigma(v_sigma,v_sigma) < 2.          (6)

Its arithmetic reason is that the free orbit Rv has positive integer covolume equal to that product, so it is a unimodular summand. The ordinary primary algorithm lists unimodular summands; taking the full mark closure of EACH returned summand, retaining ordinary rank n and deduplicating remains sound even for an incomplete output. This imported processor does not require the entire Gamma_h to be nonunimodular, a proper full core, a determinant gap, or a small native rank P.

Apply the reader in Section 4 to every returned line and keep the least original energy. All false lines are paid. On the completeness event, if some original minimum z satisfies (6) for any metric in the acquired portfolio, the least accepted original word is a true minimum. No successful output is accepted without exact original verification. A failed product test or incomplete quantum list does not certify absence of an original minimum; completeness/error allocation is inherited explicitly from the processor.

For ordinary feature dimension D=nP, the primary cost is D^{O(log D+log log(4D))} times a fixed polynomial in the written metric and lattice height, with the stated advice and error cost. The classical acquisition and <=P line readers add polynomial numerical work. Thus h polylogarithmic in N, polynomial n, and quasipolynomially many polynomial-height or explicitly quasipolynomial-height metric data give general quasipolynomial dimension dependence with a fixed exponent on the original bit height. This is ordinary Part 1 processing, not a use of a native-rank-P exponential bound. A finite metric portfolio is charged in full. The two-weight integer-hull theorem supplies such a polynomial-size hitting portfolio for any written admissible two-form cone; it does not assert that a successful cone exists on every input.

Every degree-h homogeneous polynomial is a linear functional of the full Phi_h; every quadratic form on these tags retains its mixed monomial correlations. If the inherited original tensor metric q(z)^h is wanted, it can be formed from the ordered tensor Gram G^(tensor h) restricted to the integer orbit-SUM embedding; charging the N^h-dimensional ordered tensor and its N^(2h) Gram entries is still quasipolynomial at the stated h. This does not make that rational metric integral, or make a minimum satisfy (6). Other acquired metrics can use the same complete value arithmetic.

The separately developed compressed odd-power tag (z_1^h,...,z_N^h) has only N columns, exact value lattice Z^N, and a unique rational-root projective reader for odd h. It therefore allows a larger numerical degree at the same matrix rank. The full bank here permits all mixed correlations and both parities of h; its binomial coordinate count is explicitly paid. Neither statement supplies universal metric coverage, a capped value module, or a new first-shell enumeration theorem.

## 6. Exact source pins and review scope

The following public files were read for this composition: [Integer Valued Polynomial Image Acquisition](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md), SHA256 2b9d0ecbc4e85f5da869db9f8bff9ea63d30ca63af56393158e4fd9339f12c3e, freshly FULL; [Code Separated Tensor Blocks And Original Energy Capture](CODE_SEPARATED_TENSOR_BLOCKS_AND_ORIGINAL_ENERGY_CAPTURE.md), SHA256 f58079ac00a162b63733868c5450b6e51fbbe115beba03bb4a81db5ee089cae8, freshly FULL, with operative acquisition/readout in Section 3; [Original Frame Power Readout](ORIGINAL_FRAME_POWER_READOUT.md), SHA256 9c07f4a2e83381e2931b0c918be524424bfb39d6da24251c90d33483fd83e138, freshly read through the supplied-chart prefix discussion, with the operative raw-monomial and common-pivot formulas (5)--(9). Its later applications are not part of this fresh read.

Retained FULL dependencies, with historical reviewed-precursor hashes (the linked public counterparts have publication metadata): [Full Galois Value Primitivity And Recursive Original Section Readout](FULL_GALOIS_VALUE_PRIMITIVITY_AND_RECURSIVE_ORIGINAL_SECTION_READOUT.md), 0cffbb0d06f51933247044b8852d58b3d5ce904785e1ca16758a45be017e8ecf; [Product Small Marked Lines And Direct Original Word Recovery](PRODUCT_SMALL_MARKED_LINES_AND_DIRECT_ORIGINAL_WORD_RECOVERY.md), ebe1c15028d5c5d75906e6ec7fa69e83837ceb4b0067ff9bbde9146cfb06e40e; [Two Weight Integer Hulls Hit Every Product Small Tag](TWO_WEIGHT_INTEGER_HULLS_HIT_EVERY_PRODUCT_SMALL_TAG.md), 1818d585ed636e40bac607cef344ea661a85488bf7bdca3e3c9491d52c6b07b0. Primary 1.4 and Proposition 2.3 are imported with the exact source/review scope of the product-line dependency, not claimed as a newly proved quantum algorithm. The composition in Sections 2--4 is proved directly above.
