# Original-scale coefficient decoding and Schur shortest-vector processing

Analytical audit, 10 December 2026. This note gives complete original-metric coefficient-ball acquisition at the actual integral-sublattice index, and a separate acquired Schur-class processor for one shortest nonzero coefficient through radius one. The latter charges its Schur class count and ordinary rational-block rank, without enumerating the numerical denominator of the rational block. The dense h=1 natural bank has an exact exponential index price whenever its common scalar has a nontrivial denominator. The auxiliary completion and tensor checks below concern only the named constructions.

## 1. An actual finite-index processor at the original scale

Let Gamma have a written ordinary basis of rank d, with rational positive Gram H. All coefficient integrality, identity quotients with actual lifts, reference construction and original equation readers remain acquired inputs, as in the primal-content interface. In particular, when using field-valued vanishing, require the proved bound q0(F_c(x))<=kappa H[c] and ACTUAL R-valuedness, not merely scalar-trace integrality.

Supply or acquire a full sublattice M subset Gamma on which H is integral. Its actual inclusion and index J=[Gamma:M] are obtained by HNF/SNF. Enumerate its J quotient representatives r. A primary Theorem 26.1(a) call on the SAME integral lattice (M,H), at rational target -r, lists all z in M with H[z+r]<=1. Translate back to Gamma and deduplicate. Compute its short-dual advice once by Theorem 1.4(a); allocate epsilon/J to the calls. This returns the COMPLETE original H-ball in Gamma with probability at least 1-epsilon, at cost

    J d^O(log d) poly(beta,log J,log(1/epsilon)).                 (1)

Here beta includes the written metric, sublattice and source data. The fixed original-bit exponent follows from one-shot normal forms, rational coordinate solves and the primary integral-lattice theorem. All empty/failed calls, quotient enumeration and returned points are charged; advice has expected Las Vegas cost, while list calls have their stated bounded runtime and possible omissions. No metric scaling or auxiliary projection changes the radius. An empty output is not a zero-error absence certificate.

Filter the complete list by nonzero actual coefficient, nonidentity and the exact strict inequality kappa H[c]<1. Every survivor is a valid vanishing equation on the covered reference. Every useful coefficient satisfying H[c]<=1 and that strict test is found on the completeness event, whether or not the primitive integral Gram H/content(H) has a unit vector. Process every survivor through the independently paid original reader. Neither a passing member nor a minimum-bearing reference is guaranteed by this interface.

There is a canonical, always acquired choice. Let a be the least positive integer with A=aH integral and put

    M_H={y in Z^d:Hy in Z^d}=ker(A mod a),
    I_H=[Z^d:M_H]=product_(i=1)^d a/gcd(a,s_i),                 (2)

where s_i are the positive Smith invariants of the nonsingular integer A. M_H pairs integrally with all of Gamma, so it is H-integral. Formula (2), its actual basis and the decision whether its numerical index is affordable require polynomial-bit normal forms, with no factorization of a. Formula (1) then charges I_H itself, not just its bit length. A larger verified H-integral M may be used instead and can improve this price.

A concrete low-defect class is a verified presentation

    H=H_0+(1/a)R^t C R,
    H_0 integral symmetric, C integral symmetric,
    R in Z^(k by d), a>=1.                                     (3)

Only H must be positive. The actual kernel M=ker(R mod a) is H-integral, and its computed index is at most a^k. Thus numerical a=poly(n), k=O(log n) and d=QP(n) give a genuine quasipolynomial complete-ball processor, with a fixed exponent on original written bits. No low R-module rank is inferred from low ordinary k.

The same Smith data in (2) ALWAYS acquire a presentation (3), with an intrinsic, testable ordinary defect rank. Write U A V=diag(s_1,...,s_d), with U,V unimodular and s_i dividing s_(i+1), and set k=#{i:a does not divide s_i}. These indices are the first k. For j>k the column A V e_j=U^-1 s_j e_j is divisible by a. Hence W=V^t A V has every column outside its first k divisible by a, and symmetry gives the same for rows. Take C to be W's first k-by-k block and R the first k rows of V^-1. Then V^t(H-R^t C R/a)V=(W-diag(C,0))/a is integral, so H_0=H-R^t C R/a is integral. This costs polynomial original-bit normal forms and rational arithmetic, including k=0. The number k is the minimal number of generators of Gamma/M_H and is unchanged by an integral basis change. It may equal d; no universal small-defect assertion follows. The exact index I_H in (2), often smaller than a^k, remains the charged enumeration price. The refinement acquires the decomposition rather than assuming it; a useful strict coefficient or a passing reference is still not guaranteed.

## 2. Positive integral completion and its exact residue penalty

The Socratic peer supplied the following constructive completion. Choose an integer t making N=a(t Id-H) diagonally dominant with nonnegative diagonal, using the least denominator a above. Decompose N=D^t D integrally. For each off-diagonal entry n_ij, use rows supported on e_i+sign(n_ij)e_j whose squared weights sum to |n_ij|, then use diagonal rows for n_ii-sum_(j!=i)|n_ij|. Represent each nonnegative weight by at most four integer squares. The inherited unconditional expected polynomial-bit four-square algorithm gives at most

    r<=4[binom(d,2)+d]=2d(d+1)

rows, independent of the original bit length. One may retain all four allocated rows even for zero weights, making r=2d(d+1)>=1; this avoids an empty auxiliary block. A binary-square expansion would instead put a bit-length factor in the quantum dimension and is NOT used for this bound. All output row heights and t,a have polynomial original bit size. Define

    B_aux=[[a Id_r,D],[D^t,t Id_d]],
    B_aux[(x,y)]=a||x+Dy/a||^2+H[y].                            (4)

This is positive integral. It is primitive: a common divisor g>1 of all its entries divides a,t and D, so (a/g)H=(a/g)t Id-D^tD/g is integral, contradicting the minimality of a. Primary advice plus radius-one decoding at zero therefore lists zero and exactly its units on the completeness event, with its full dimension d+r and written heights paid. Purely auxiliary units, if any, project to y=0 and are discarded.

The exact projected list is

    {y in Z^d:H[y]+a dist(Dy/a,Z^r)^2<=1}.                     (5)

This is a valid nonintegral-metric processor, but the extra term is not free. It can omit original H-short coefficients. To remove it by affine centers, let M_D=ker(D mod a), enumerate its J_D=|im(D mod a)| classes and query the center (D r/a,0) for each representative r, retaining only y in r+M_D. The squared distance is a||x+D(y-r)/a||^2+H[y], so an integral x cancels the extra square exactly on that class. This costs J_D calls. Equivalently, M_D is H-integral by (4), so the direct coset algorithm of Section1 gives the same complete H-ball in dimension d. The auxiliary dimension supplies no saving in the number of these specified residue centers.

As a sharp scoped loss, take H=G_0/2, where G_0 is the integral Gram of an orthogonal sum of E8 lattices. Then min H=1. In (4) a=2 and D^tD=2t Id-G_0 is invertible modulo two. A nonzero projected unit would require H[y]=1 and Dy even; invertibility forces y even, impossible at H[y]=1. A nonzero kernel vector has B_aux-norm at least2. Hence this entire completion has no units although the original H-ball has nonzero vectors. This is a failure of the zero-centered lift for this family, not a statement about arbitrary tensor or quantum methods.

## 3. Exact index on the already acquired dense natural bank

Suppose H=(b/a)G_0, gcd(a,b)=1, and G_0 is positive integral unimodular of rank d. Then aH=bG_0 is invertible modulo a. Formula (2) gives M_H=a Z^d and I_H=a^d. Since D^tD=-bG_0 modulo a in the completion, Dy=0 modulo a also forces y=0 modulo a. Thus

    J_D=a^d EXACTLY.                                          (6)

Moreover, any full H-integral sublattice of index J has integral Gram determinant J^2(b/a)^d. Coprimality implies a^d divides J^2 and therefore J>=a^(d/2). This is a price for full affine-coset decoding via an integral sublattice in this SAME metric. It does not bound a cap-only cover, adaptive algebraic extraction or changed references.

This applies to the actual h=1 dense binary natural bank, not just a free comparison. Natural64 proves H_B=rho G_0 on Gamma_I, rho=w_B/2, ordinary rank d=2n, and local isometry of G_0 with the identity at every prime for every canonical unitary I. Thus G_0 is integral and its determinant is a positive rational unit at every prime, hence det G_0=1. Write the acquired rho=b/a in lowest terms. The specified completion/canonical kernel requires a^(2n) cosets; every H_B-integral sublattice requires at least a^n. If a>=2 this is exponential in n, despite polynomial coefficient rank. If a=1 the original integral-metric primitive procedure already applies.

Independently, natural64 already proves kappa rho>=B^L for integer physical grade B>=1, so no nonzero coefficient passes its strict full-sphere norm test in this h=1 natural metric. This note does not relabel that result as a general obstruction: it computes the exact additional integralization price for this specific actual bank. Other references, higher h, mixed arithmetic and the low-defect class (3) remain separate.

## 4. Two scale diagnostics for proposed unimodular and tensor repairs

First suppose an ACTUAL positive integral unimodular lattice Lambda surjects onto Gamma, with primitive kernel, and its orthogonal quotient metric is exactly S=H/c. In an adapted integral basis, the inverse auxiliary Gram is integral and its quotient block is S^-1=c H^-1. Therefore c H^-1 must be integral. If b_dual is the rational bilinear content of H^-1, then c b_dual is a positive integer, so c>=1/b_dual. A unit auxiliary vector gives H-norm at most c after projection, and the resulting uniform strict evaluation test is kappa c<1. This exact-isometric quotient route has therefore retained the existing integral-dual content scale; unimodularity or determinant one does not remove it. No existence or free acquisition of such a completion is inferred. The direct positive sum diag(H,H^-1) has determinant one but is generally nonintegral, while the canonical integral dual cross-pairing is indefinite and cannot be used in the positive primary theorem.

Second consider exactly the ordinary endomorphism tensor Gram H^-1 tensor H, not an arbitrary tensor bank. Write H=a_0 G with G primitive integral and e the least integer for which eG^-1 is integral. Its rational bilinear content is 1/e, so its primitive integral norm on integer matrices A is e||A||_HS,G^2. Any unit A has rank one. Indeed, at rank r, the ordinary integer exterior-power matrices and the integral forms wedge^r G and wedge^r(eG^-1) imply e^r||wedge^r A||^2 is a positive integer. For the nonzero physical singular values sigma_i this means product sigma_i^2>=e^-r. But sum sigma_i^2=1/e gives product sigma_i^2<e^-r if r>1, by AM-GM. Factor the resulting integer rank-one matrix as A=x y^t with integral nonzero x,y. Its unit equation is

    1=G[x] (eG^-1)[y],

so G[x]=1. Unit extraction from this scalar-canceling tensor thus cannot create a primal primitive-unit vector where none exists. Matrix dimensions, all false auxiliary outputs and the integer factorization are paid. This says nothing about other tensors, higher radii or nonzero affine targets.

## 5. Credit, acquisition and remaining target

The ordinary integral-dual/content and radius-one contracts are the published [ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING](ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md), SHA256 `dc0845fd25c7ebb3be457b274140f752fb592ad6ee7f58be859d73448b157c8e`; its Sections1-5A were freshly read. The direct coefficient equation and original-readout scope is [PRIMAL_INTEGRAL_CONTENT_AND_SINGLE_FIELD_EQUATION_READOUT](PRIMAL_INTEGRAL_CONTENT_AND_SINGLE_FIELD_EQUATION_READOUT.md), publication SHA256 `c399b2cf1493b69d96f08da6ab98ab8f5df1c467eaff9bb0a6bb1e78d149dc24`, retained FULL. [Primary Theorems 1.4(a) and 26.1(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) retain the recent operative-statement review. Finite quotient enumeration and translated decoding are elementary compositions of those existing primitives, not new quantum algorithms or a claimed new general integralizer theorem.

The concrete dense metric input is the FULL-reviewed [dense binary natural Gram](DENSE_BINARY_NATURAL_GRAM_AND_EXACT_FIRST_PRIMAL_CONTENT.md), reviewed private precursor SHA256 `5e9fb3d3dd872535f8d05e7813de6911bd1eb02186339c68b706537ad1a30925`, freshly read in full here. Its actual coefficient lattice and all-prime metric normalization, not a natural unsaturated surrogate, are used in Section3. The inherited unconditional expected-bit four-square contract is explicitly recorded in the opening of published [ALL_METRIC_NORMALIZATION_SCOPE](ALL_METRIC_NORMALIZATION_SCOPE.md), SHA256 `56deb1e4e564281cf4174ca370d9826fcd52e7d5e5b456f8fce16dc8e06c952e`, freshly read for that scope; no new primary four-square proof is asserted.

The positive extension is precise: an acquired small-index integral sublattice, in particular a verified low ordinary-rank fractional defect, permits complete coefficient search in the ORIGINAL radius-one ball at the actual numerical quotient price. A useful coefficient still needs the stated norm test, actual nonidentity and paid original reader. No new minimum-bearing high-minimum family is obtained here, and the exact dense-bank calculation explains why the proposed general completion does not automatically furnish one.

## 6. A shortest-coefficient processor without numerical denominator enumeration

There is a stronger operation when only ONE shortest nonzero coefficient through radius one is required. Root proposed the Schur-class construction below, independently checked by the Socratic peer and proof auditor. Permute the acquired Smith fractional indices to the end. In the resulting actual unimodular coordinates write

    H=[[G,C],[C^t,D]],  G integral positive of rank p=d-k,
    C integral, D rational, T=G^-1 C, S=D-C^t G^-1 C>0.          (7)

Any other acquired unimodular coordinate split with G and C integral is equally admissible; k then denotes its chosen rational-block rank. Smith supplies a guaranteed split, not a claim that every Smith basis minimizes J or makes G unimodular.

The good Smith columns and symmetry proved in Section1 make both G and C integral. Acquire the ACTUAL lattice Lambda={t in Z^k:Tt in Z^p} and its index J=[Z^k:Lambda] by integer kernels/HNF/SNF. This is the image order of C in Z^p/G Z^p, so J divides det G and J<=det G. Its basis, exact index and representatives require polynomial-bit normal forms plus J steps for enumeration, with no factorization. In particular J=1 when G is unimodular. The numerical denominator of D does not enter this quotient; it remains charged through written bits. The acquired G,C can themselves be large, and J is not asserted uniformly small.

For a representative r and t in r+Lambda, the bijective integral change z=x+T(t-r) gives

    H[(x,t)]=G[z+Tr]+S[t],
    (z,t) in Z^p times (r+Lambda),  x=z-T(t-r).                 (8)

Thus the two minimizations in this ONE class are independent. For every nonzero class r+Lambda, list z with G[z+Tr]<=1 using primary26.1(a) on the same integral lattice (Z^p,G), target -Tr, and choose a least-energy listed z. Solve exact rank-k CVP on r+Lambda with Gram S to obtain a least-energy t. If the first list is empty, skip the class. Otherwise combine these two minimizers by (8), and retain the result exactly when its total H-energy is at most1. Since t cannot be zero in this class, the reconstructed coefficient is nonzero. On the primary completeness event, if any point of the class has total energy at most1, its G-component and a true G-minimizer lie in the queried ball. The retained product is therefore the true class minimum, not merely a separately short pair.

For the zero class take r=0. Exclude the zero/zero product. If z and t are both nonzero then G[z]>=1 and S[t]>0, so their sum exceeds1. The only possible nonzero minima through1 are consequently: a G-unit with t=0, obtained from the zero-centered primary list; or z=0 and a shortest nonzero t in Lambda under S, obtained by exact rank-k SVP. Reconstruct x=-Tt in the second case. Compare these candidates and those from all nonzero classes. This returns a true shortest nonzero Gamma vector whenever its H-energy is at most1, and otherwise reports no such vector, on the completeness event. With k=0 use only the integral unit case; with p=0 set det G=J=1 and use the rank-k rational-metric SVP directly. The rank-zero coefficient module has no nonzero vector.

Compute the primary short-dual advice once for G and reuse it. Allocate error epsilon/J to its at most J list calls. Exact low-rank CVP/SVP uses rational Gram inner products, including all targets, zero cases and false classes. The resulting cost is

    J [ (d+1)^O(log(d+2)) + 2^O(k) ]
        * poly(beta,log J,log(1/epsilon)),                     (9)

with the primary advice's expected Las Vegas cost and possible list omissions exactly as in Section1. All one-shot Smith, Schur, kernel and reconstruction heights are polynomial in the original written input with an absolute height exponent. The classical single-exponential dimension contract is the already used rational-Gram interface in published [CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md), SHA256 6581928795dad6bbe216dab54eece6cb6554985202b860874cd4cd1465cf8850, freshly read in full. Its direct primary is [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf), Theorem3.1/Corollaries3.2-3.3, the explicit polynomial input-bit paragraph on printed page6, and the target-bit paragraph in Section3.3, freshly checked here. No algebraic Cholesky extension is required. Even the conservative inherited 2^O(k^2) version suffices for general quasipolynomial k=polylog(n), d=QP(n), provided J is also quasipolynomial. In the sharper bound no factor numerical a, a^k or an auxiliary lattice dimension is inserted; arbitrary binary-large denominators of D are allowed.

The full-ball index lower bound in Section3 is unchanged: (9) retrieves one shortest point and does not enumerate that ball. For its dense scalar metric H=(b/a)G_0 with a>1 and gcd(a,b)=1, every Smith invariant of aH is b, so k=d. The new operation then has an unrestricted rank-d exact solver, not a new generic quasipolynomial bound for that bank. Conversely, when J=1 and the requested threshold is STRICTLY below1, no nonzero G-component can qualify: only rank-k S-SVP is needed and the resulting processor is classical. No quantum integral list is necessary in that restricted case.

For a concrete cost separation take integer v in Z^p and a>=2, and H=[[Id,v],[v^t,||v||^2+1/a]]. Its canonical integral-pairing index I_H is a, but the DISPLAYED coordinates directly give the verified split G=Id, J=1, S=1/a; no property of an arbitrary Smith basis is required. The exact shortest vectors are +/−(-v,1), of H-energy1/a, obtained without enumerating a residues. A full H-ball can contain on the order of sqrt(a) points, so its enumeration is deliberately a different task.

The output here is one shortest coefficient, NOT the complete H-ball or every useful nonlinear coefficient. An empty report or a threshold decision has only the primary completeness guarantee. To infer a useful equation from the returned minimum, every nonzero vector in the selected bank must be eligible and nonidentity with a paid original reader, or an additional selection mechanism must be supplied. If a minimum fails an extra identity, nonradial or readout filter, that failure does not exclude another useful coefficient. A passing strict evaluation bound still uses the ORIGINAL H-energy and the previously acquired reference. No new minimum-bearing original high-minimum family is asserted by this processor or its scalar example.

Reviewed private precursor: SHA256 `e14c26afc237147a0cd23c9cec8bb7821d7b222a79f3848b8334bbef51e107fb`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed precursors; the linked published versions retain their recorded proof scope.
