# Classical unit-tag readout from a finite projective relation locus

Analytical companion, 9 December 2026. Root requested this scoped extension after the homogeneous binary reader. All four FULL private saved-copy analytical reviews PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical program, numerical replay or formal verification is claimed. The result prices a supplied relation family with a tested finite projective locus; it supplies no universal relation or coverage theorem.

## 1. Original input and finite-locus gate

Use the actual unary input and tag of the published [binary reader](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md): dyadic K=Q(zeta_(2n)), R=O_K, a fractional ideal I, original positive rational invariant Gram q, cap B>=0, a verified augmentation-one unit C in Z[Gamma], inverse V, and A=C+M N_Gamma>=0 of numerical degree D. Put Y(x)=chi_A(x). Choose distinct automorphisms gamma_0=1,gamma_1,...,gamma_r and acquire the fixed field E=K^H, H=<gamma_1,...,gamma_r>, of ordinary degree e. This degree can equally be found as the dimension of the simultaneous rational fixed space; no primitive element of E is required by the algorithm.

Supply finitely many homogeneous F_l(U_0,...,U_r) over K, allowing different homogeneous degrees. Put f_l(Z)=F_l(1,Z_1,...,Z_r). The operative geometric gate is that

    Z={z in (Kbar^times)^r: f_l(z)=0 for every l}          (1)

is finite, possibly empty. This is a geometric condition over an algebraic closure, stronger than finiteness of its K-rational points. For fixed r and a fixed maximum degree h, test it and extract all K-rational tuples by classical exact elimination and number-field polynomial factorization. Add the equation T product_j Z_j-1 to exclude coordinate-zero components before testing. Fixed variable count and numerical degree bound the elimination degrees independently of n and the original coefficient height. Repeated input forms can first be reduced to a basis in the bounded monomial dictionary. A positive-dimensional result reports that this interface does not apply; it is not an empty-cap certificate.

The inherited fixed-variable/fixed-degree extraction is the one in BINOMIAL_READOUT_OF_CONJUGATE_WORDS, "Projective lines from several relations." A separating linear form for the finite reduced algebra and its univariate representation recover all points; keep exactly roots in K and verify their coordinates in the original equations. The auxiliary inverse-product coordinate has bounded degree in this fixed regime. All elimination, empty loci and rejected tuples have polynomial bit cost with a fixed exponent on original height. No estimate h^{O(r)} for growing r is assumed here.

Alternatively, for growing r one may supply a COMPLETE rational univariate representation of (1), together with an exact completeness certificate whose verification is actually performed and charged. This is a separate input contract, not a free oracle. Charge all written representations, verification, root extraction and coordinate heights. A claimed finite list without paid completeness does not satisfy this alternative. The rest of the argument is polynomial in the number and written size of the extracted tuples, in n,D and in the original height, apart from the rank-e lattice search.

## 2. Recover bounded original ratios without integer factoring

Acquire d,H0>=1 with dI subset R and all power-basis coefficients of dx bounded by H0 for q(x)<=B. An inverse-Gram diagonal bound suffices. Put J=(nH0)^n. The binary reader's adjugate proof applies to EVERY automorphism gamma_j: multiplication by dx has entries bounded by H0, and gamma_j permutes the power-basis coefficients with signs. Therefore each reduced rational coefficient of

    delta_j=gamma_j(x)/x                                 (2)

has numerator and positive denominator at most J for every nonzero capped x. Only log J is used.

For each extracted tuple beta=(beta_1,...,beta_r) in (K^times)^r, separately choose b_j with b_j beta_j integral, set A_j=|N(b_j beta_j)|, and use Q_j=1+(2J^2+1)b_j A_j. Evaluate chi_V(beta_j) modulo Q_j by signed binary powers. All factors are units there; adjugates and extended gcd give their inverses without factoring Q_j or A_j. Rationally reconstruct each coefficient within the bounds J and reject failed reconstructions. Genuine tuples always survive because

    gamma_j(Y(x))/Y(x)=chi_C(delta_j),
    delta_j=chi_V(beta_j) in R[1/(b_j A_j)].              (3)

Absolute norm padding cancels in each ratio. Thus the true denominator is coprime to Q_j even if the unknown N(dx) is not. The inverse V is charged by coefficient bit length, not numerical exponents. False roots may reconstruct unrelated bounded delta_j; the next exact original-source check handles these cases without expanding their true huge Laurent products.

## 3. Simultaneous original sections and equation filtering

Compute the rational kernel

    U=intersection_j ker(gamma_j-delta_j).                (4)

It is zero or a single E-line. Indeed if u!=0 solves all equations, then uE is contained in U, and any nonzero v in U has gamma_j(v/u)=v/u for every j. Acquire the actual saturated lattice L=I intersect U by rational equations and integer normal forms, retaining the ORIGINAL Gram. Its rank is e whenever U is nonzero. Intersections are not projections and no principal generator of I is sought.

Reject zero kernels. Find an exact shortest nonzero word w in each remaining L by deterministic classical SVP. Reject if its energy exceeds B, and otherwise test all supplied F_l on its actual tag tuple by forward evaluation, charging numerical D and the written relation degrees. This one-word test is complete for the entire nonzero line: for t in E^times, gamma_j(t)=t and commutativity gives gamma_j(chi_A(t))=chi_A(t). Consequently every tag slot of tw is multiplied by the same nonzero chi_A(t). Homogeneity makes each F_l vanish identically along the line or nowhere along it. This argument works for full-Gamma C and for all homogeneous degrees separately.

Compare accepted line minima. A genuine relation-zero word through B supplies its actual ratio tuple in (1), reconstructs every genuine delta_j, and belongs to a retained line whose minimum is no longer. Every accepted line passes the original equations. Thus the algorithm returns the least original relation-zero energy and all its ties, or certifies no nonzero such word through B. For all ties, solve CVP to zero in the 3^e classes modulo3L at the winning grade; distinct shortest words cannot share a class. Deduplicate actual original words. This is not enumeration of all words through a binary-large radius.

## 4. Cost, provenance and limits

For fixed r,h, the extraction has polynomial bit cost. There are only boundedly many geometric tuples, with polynomial coefficient heights. Rational reconstruction, kernels, HNF and forward tests have fixed polynomial original-height cost. The total is 2^{O(e)} poly(n,D,beta+1), with constants depending on the FIXED r,h, and with every failed branch charged. Thus e=O(log^2 n) and numerical D quasipolynomial give a classical strict-quasipolynomial reader. Under the supplied-certified-representation alternative, charge its full verification/extraction cost and tuple sizes, then add the stated per-tuple costs; no unproved growing-variable elimination estimate is hidden.

The immediate operative ratio/section proof is [CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md), frozen78 SHA256 6581928795dad6bbe216dab54eece6cb6554985202b860874cd4cd1465cf8850. Its exact modular denominator safety, fixed-height adjugate bound and actual-line/all-ties arguments are reproduced here for several ratios. Classical polynomial factoring uses [A.K. Lenstra, Section4 and Theorem4.5](https://ir.cwi.nl/pub/2541/2541D.pdf); exact original lattice search uses [Micciancio--Voulgaris, Theorem3.1 and Corollaries3.2--3.3](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf). These primary statements and entry-bit passages were directly reopened; this is not a reproof of the primary algorithms.

The finite projective-locus extraction is explicitly inherited from [BINOMIAL_READOUT_OF_CONJUGATE_WORDS](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md), SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda, fully read. The new combination replaces that prior's ideal-factorization ratio reconstruction by the unit inverse and bounded rational reconstruction, then uses the original small-field section. A finite locus is a sufficient gate; an arbitrary multi-tap equation need not satisfy it. Low dimension alone also does not make its inverse under chi_V a union of linear spaces. No unknown minimum, occupied packet, finite locus or useful relation is presumed acquired on every input.

Review record: all four FULL private analytical reviews through (4), Sections1--4 PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical execution or formal verification is claimed.
