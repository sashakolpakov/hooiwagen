# Classical original-metric readout of homogeneous binary unit-tag relations

Analytical note, 9 December 2026. Root proposed the ratio reduction; the Socratic peer independently checked it and authored this proof. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical program, experiment or formal proof verification is claimed. This is a reader for a SUPPLIED relation, not a theorem acquiring a relation on an unknown minimum.

## 1. Input, exact output and classical cost

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], Gamma=Gal(K/Q). Supply an actual fractional ideal I, a positive rational invariant metric q(x)=Tr(alpha x bar(x))/n with alpha totally positive, and a rational cap B>=0. Supply a verified C in Z[Gamma]^times of augmentation1, put V=C^(-1), and choose M>=0 so A=C+M sum Gamma is nonnegative, of degree D=1+Mn. Put Y(x)=chi_A(x). Supply an automorphism sigma in Gamma, its fixed field E=K^sigma of degree e over Q, and a NONZERO homogeneous polynomial F(U,T) in K[U,T] of total degree h. The fixed degree e can be computed from sigma's order; no field generator or minimum is supplied.

There is a deterministic CLASSICAL operation which either certifies that no nonzero x in I with q(x)<=B satisfies F(Y(x),sigma(Y(x)))=0, or returns the least squared energy among those words and ALL words attaining it. Its bit cost is

    2^{O(e)} poly(n,h+1,D,beta_src+1),                     (1)

with an absolute exponent on original written height beta_src, including the cap and coefficient data. In particular e=O(log^2 n) and h,D<=exp(O(log^2 n)) give strict quasipolynomial cost times a fixed polynomial in original height. The output is not the list of all relation-zero words through an arbitrary binary-large cap. If the supplied relation covers any original minimum through B, the operation returns that original minimum and all original minima satisfying the relation. To obtain every original minimum, coverage of the entire original first shell is required.

B=0 has no nonzero targets. A nonzero constant F also has none. The remaining proof assumes B>0 and h>=1. C,V are checked by integral group-ring multiplication; V is acquired by inverting the n-dimensional regular matrix if not supplied. Its coefficient BIT lengths are polynomial by the adjugate bound, even if its numerical coefficients are huge.

## 2. Factor the relation and bound every genuine original ratio

For nonzero x all conjugates and Y(x) are nonzero. Homogeneity gives F(Y,sigma Y)=Y^h f(sigma Y/Y), where f(T)=F(1,T) is nonzero. Factor f over K and retain each distinct nonzero K-root beta. There are at most h. Classical polynomial bit-time number-field factorization supplies these roots and polynomial-bit representations; an irreducible factor of degree at least two has no K-root and contributes no branch. A.K. Lenstra's [Factoring polynomials over algebraic number fields](https://ir.cwi.nl/pub/2541/2541D.pdf), introduction and Section4, especially Theorem4.5, supplies the deterministic polynomial contract. Its Section4 chooses a small good prime by divisibility tests and finite-field polynomial factorization; no rational integer-factorization oracle is required.

For a genuine word set delta=sigma(x)/x. Since Gamma is abelian and the absolute norm is rational,

    sigma(Y(x))/Y(x)=chi_C(delta),
    delta=chi_V(beta) whenever beta=sigma(Y(x))/Y(x).       (2)

The padding cancels exactly. A direct evaluation of the signed product chi_V(beta) could have enormous intermediate height on a false root, so it is not used.

Acquire d>=1 with dI subset R. Let G0 be the original rational Gram in the power basis. A rational diagonal bound from G0^(-1) gives an integer H>=1 such that every capped x has all power-basis coefficients of u=dx bounded by H: for example choose H^2>=d^2 B max_j(G0^(-1))_(jj). Integer square comparisons acquire such a bound with polynomial logarithmic height. No numerical scan to H or B occurs. Multiplication by u has a signed negacyclic matrix whose entries have magnitude at most H. Its determinant is N(u), a nonzero integer. Its adjugate entries have magnitude at most (sqrt(n-1)H)^(n-1), while |N(u)|<=(sqrt n H)^n. The coefficients of sigma(u) are signed permutations of those of u. Hence every coefficient of delta=sigma(u)/u has a reduced rational numerator and positive denominator bounded by

    J=(nH)^n.                                             (3)

Indeed the unreduced numerator is at most nH(sqrt(n-1)H)^(n-1)<=J, and its denominator is at most J. The common denominator d cancels in the ratio. This proof bounds actual capped ratios without acquiring any word or factoring its norm.

## 3. Bounded modular evaluation and rational reconstruction

For a retained root beta choose integer b>=1 with r=b beta in R and put A0=|N(r)|>=1. Compute these exactly and set

    Q=1+(2J^2+1)b A0.                                    (4)

Then Q>2J^2 and gcd(Q,bA0)=1. In the finite algebra R/QR, beta=r/b and every Galois conjugate of beta are units. Their inverses are obtained by multiplication-matrix adjugates and integer extended gcd, without factoring Q or A0. Evaluate chi_V(beta) modulo Q by signed binary powering of these units. The modulus and every retained entry have polynomial bit length in n,h,D,beta_src; the exponent bit lengths, not numerical sizes of V, control this step.

For EACH power-basis coordinate, use bounded rational reconstruction to seek a reduced fraction a/c with |a|<=J, 1<=c<=J, gcd(c,Q)=1 and a/c equal to the recorded residue modulo Q. Such a fraction is unique: two possibilities have cross difference of magnitude at most2J^2<Q and divisible by Q. The extended-Euclidean continued-fraction algorithm recovers it in polynomial log Q time or reports failure. Reject any failed coordinate. A genuine delta always reconstructs: its exact expression chi_V(beta) lies in R[1/(bA0)], so its reduced coefficient denominators are coprime to Q, and (3) supplies both bounds. This does not assume that the unknown norm N(dx) is coprime to Q separately.

A false root may reconstruct a bounded field element different from its true huge Laurent value; no expanded equality to that value is required. The following exact original-source tests make such a proposal harmless. Every failed root, reconstruction, kernel and cap test is charged in(1).

## 4. Actual fixed-field lines, exact minima and all ties

For each reconstructed delta compute over Q

    U_delta=ker(x -> sigma(x)-delta x).                    (5)

This is zero or a single E-line. If u!=0 solves the equation, all uE solve it, and any other solution divided by u is fixed by sigma. Compute the actual intersection L_delta=I intersect U_delta by clearing rational denominators and integer HNF in the ORIGINAL coordinates. Its ordinary rank is e when the line is nonzero. Restrict the original Gram and solve exact SVP in this lattice. All matrix, lattice and Gram heights remain polynomial in the original data and log J; the operation does not choose a principal generator of I or replace the intersection by a projection.

Reject a zero kernel or a line whose shortest energy exceeds B. Otherwise evaluate the original F(Y(x),sigma(Y(x))) on one exact shortest line word x. This evaluation charges numerical h,D and has polynomial height on the cap. If it is nonzero, discard the line. If it is zero, EVERY nonzero word on the line satisfies the relation: sigma(x)/x=delta is constant, so sigma(Y(x))/Y(x)=chi_C(delta) is constant, and F is homogeneous. Therefore this final check never rejects a line merely because the returned shortest word differs from a higher-energy witness. It also removes every erroneous reconstruction that proposed a non-solution line.

Take the least energy of all accepted lines. A genuine capped relation-zero word supplies one root beta and reconstructs its exact delta, hence its line is present. Conversely every retained word lies in the original ideal, obeys the original cap and satisfies the original equation. The smallest accepted energy is thus the exact least relation-zero energy; if there are no accepted lines the relation has no nonzero original solution through B.

For all ties, process each accepted line having that least energy mu. Enumerate its 3^e classes modulo3L_delta and solve exact CVP to zero in each class, retaining energy mu and deduplicating in original coordinates. Distinct shortest vectors cannot share a class: their distance is at most2sqrt(mu), while a nonzero vector of3L_delta has norm at least3sqrt(mu). Thus one nearest point per class retains all ties. The zero class, duplicate lines and all rejected classes are charged. This remains 2^{O(e)} times polynomial height and is not a binary-radius ball enumeration.

The deterministic exact SVP/CVP input is the rational restricted Gram. [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf), Theorem3.1 and Corollaries3.2--3.3 with the polynomial entry-bit convention, supplies the single-exponential dimension bound. Exact rational inner products implement this interface; no algebraic Cholesky coordinates are added. The already-reviewed elementary-symmetric energy-section note reproduces the same actual-section and modulo3 all-ties composition. There is no quantum affine-ball decoder in this theorem.

## 5. Exact two-character extension

The same output and classical cost hold more generally for two written nonnegative exponent vectors A0,A1 in Z[Gamma] and a verified integral group-ring UNIT C satisfying A1-A0=(sigma-1)C. No augmentation-one requirement on C is needed here. Put D0=max(1,aug(A0),aug(A1)); the two augmentations are equal by the displayed identity. Supply the same nonzero homogeneous F, now evaluated at chi_A0(x),chi_A1(x), and replace numerical D in(1) by D0. For every x!=0,

    chi_A1(x)/chi_A0(x)=chi_C(sigma(x)/x).                  (6)

Thus each nonzero K-root beta of F(1,T) gives the identical bounded candidate delta=chi_(C^-1)(beta). Equations(3)--(5), all false-root filters and the fixed-field-line proof remain unchanged. Both character values are nonzero on a nonzero field word, and their ratio is constant on each E-line, so one exact original relation test still determines the entire line. Forward checks charge numerical D0; the binary size of C and its inverse is charged in beta_src. This includes the norm-padded orbit pair as a special case and adds no supplied-relation coverage assertion.

## 6. Provenance, limits and the remaining supplier

The tracked [NORM_PADDED_GROUP_RING_UNIT_TAGS_AND_SOURCE_IMAGE.md](NORM_PADDED_GROUP_RING_UNIT_TAGS_AND_SOURCE_IMAGE.md), SHA256 dc89b1fb450ba51734ade6c3f14051eef83d65b231d53f9a1b0e34a5ff385854, supplies the exact unit-tag inverse and capped modular signed-power mechanism. Here the unknown quantity is a bounded RATIONAL ratio, so (3)--(4) use coefficientwise rational reconstruction in place of bounded integral centering. The bounded ratio estimate is the standard original-cap adjugate argument, reproduced above.

External [BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md) at immutable b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda, gives invertible-exponent readout using certified integer factorization. It does not directly apply to the singular physical operator (sigma-1)C here. The tracked [SMALL_TAP_BINOMIAL_LINE_COVERS.md](SMALL_TAP_BINOMIAL_LINE_COVERS.md), SHA256 d2d7e0159b4529e59f3da3c6c5cf7c150dd9a71bb1fc62ed3ab3ccba10f69bf8, already acquires small-field line covers for singular binomials, but its ratio reconstruction uses quantum factorization. The present special form has the integral group-ring inverse V and therefore recovers the ratio classically, with no root-of-unity enumeration or integer factoring. The fully read operative priors are credited for these separate roles, not for a general classical singular-binomial algorithm.

The actual-section/all-ties predecessor is [ELEMENTARY_SYMMETRIC_ENERGY_CONTENT_AND_CAP_SPARSE_SECTIONS.md](ELEMENTARY_SYMMETRIC_ENERGY_CONTENT_AND_CAP_SPARSE_SECTIONS.md), SHA256 ede90c88c6d615c3a8c15c52de503bf8a6c8dace25781d8744f535c514baf428. Classical K-polynomial factorization, rational reconstruction, exact normal forms and rank-e SVP/CVP account for all operations. No claim is made that an arbitrary supplied relation in three or more tag taps reduces to these lines, or that any source has an acquired homogeneous binary relation covering a minimum. Homogeneity is what makes final line filtering complete. Affine congruences, inhomogeneous equations and full capped lists require their own output and cost contracts.

All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
