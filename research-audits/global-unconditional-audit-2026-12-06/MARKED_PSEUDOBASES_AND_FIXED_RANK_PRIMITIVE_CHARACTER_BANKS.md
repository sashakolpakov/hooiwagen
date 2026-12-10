# Input-derived pseudobases and primitive-source arithmetic at fixed rank

Analytical repository companion, 2026-12-09. Root proposed the input-only ideal splitting and the broader primitive-source interface; Socratic peer checks the actual module, metric, local patterns and original-height contract below. The FULL-reviewed private precursor is preserved unchanged. No mathematical program or experiment is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. Written marked input and an invariant primitive source

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and N=nr. Supply an ordinary integral basis of a lattice L, an integral mark J with minimal polynomial X^n+1, and a rational positive Gram G satisfying J^T GJ=G. These conditions are exact input conditions; r is fixed for the principal cost statement. The action zeta->J makes L a torsion-free R-module of rank r. Put i=J^(n/2), so i^2=-1 and i is orthogonal for G. Define

    L^prim={x in L:x notin (2+i)L and x notin (2-i)L}.        (1)

Both membership tests are ordinary lattice membership in explicitly written integral matrix images. Since i^(-1)=-i, the cross term <y,iy>_G is zero. Therefore q((2±i)y)=5q(y) for q(y)=y^T Gy. EVERY nonzero minimum of L belongs to (1), including every tie: otherwise division would produce a source word of smaller energy. This uses no canonical-unitary or unary hypothesis and no restriction on the invariant positive weight. It does not put every capped word in (1), and it does not acquire a minimum.

## 2. A polynomial-height pseudobasis from the original marked lattice

Identify L tensor Q with K^r as follows. Greedily choose ordinary basis vectors whose J-orbits increase rational rank, until r complete orbits have been selected. Their vectors J^a u_j, 0<=a<n, form an N-dimensional rational basis. Invert this written rational matrix to obtain K-coordinates. Powers of J, rational rank tests and the coordinate inverse have polynomial bit height and cost in N and the original input height beta. This supplies an actual coordinate map, not an isometry or an ideal-class oracle.

In these FIXED original K-coordinates, form for each j the lattice L_j=L intersect {x_1=...=x_j=0}, directly by rational kernel and ordinary HNF from the original basis. The projection of L_j to coordinate j+1 is a nonzero full fractional R-ideal I_j. Acquire an ordinary basis u_1,...,u_n of I_j and lifts x_l in L_j with that coordinate u_l, using the same image/preimage normal forms. Acquire I_j^(-1) by its defining conditions a I_j subset R. These are ordinary lattice constraints in the explicit multiplication representation of K.

Because the u_l generate I_j as an R-ideal and R is maximal, sum_l u_l I_j^(-1)=R. Solve

    sum_l u_l v_l=1, v_l in I_j^(-1), and put b_j=sum_l v_l x_l.
    L_j=I_j b_j direct_sum L_(j+1).                         (2)

The equation is an ordinary integer linear solve: expand each v_l in the acquired basis of I_j^(-1) and use HNF on the product generators. For every y in I_j, each yv_l lies in R, so yb_j belongs to L_j. Its coordinate j+1 equals y. Subtracting this section from any word leaves precisely L_(j+1), proving both inclusions and directness in (2). Recursion yields the ACTUAL pseudobasis L=direct_sum_j I_j b_j, with the actual coordinate conversion retained.

No ideal is principalized and no integer or ideal norm is factored. For heights, every L_j is computed from the ORIGINAL coordinate flag, not from repeatedly sheared bases. Its image ideal, lifted basis, inverse-ideal constraints and the integer solve have polynomially bounded minors in the original data. The sums defining b_j use these directly bounded inputs. Standard integer normal-form bounds therefore give polynomial bit heights and cost in N,beta, with an absolute exponent on beta. The number of stages is r. This height reset is part of the algorithm, not an assumption that iterated arbitrary basis choices remain small.

## 3. Complete unconditioned multicharacter modules

In the acquired pseudobasis write x=sum_j y_j b_j with y_j in I_j independently. Supply P raw NONNEGATIVE multicharacter columns

    Chi_l(y)=product_(j=1)^r product_(gamma in Gal(K/Q))
                                      gamma(y_j)^(E_(l,j,gamma)),
    T=max_l sum_(j,gamma) E_(l,j,gamma).                      (3)

The numerical degree T and all written coefficient/ideal heights are charged. Signed exponents on possible zero coordinates are not included. Equal columns may be merged. For each j use the pinned deterministic unary character theorem on I_j and its P-column exponent bank, including constant columns. Acquire its exact R-value module. The Hadamard product of these r modules is exactly the joint R-value module V of (3): the source coordinates are independent and coordinatewise multiplication is bilinear. Compress by ordinary HNF after each product. Ordinary bases have at most nP generators; products of their generators suffice, and their span is automatically R-stable. This gives polynomial overhead in r,n,P beyond the unary operations, without enumerating tuples of source words.

Column-ideal heights can grow with numerical T. No global binary-exponent bound is asserted. The pinned unary theorem's polynomial numerical-degree/input-height contract and ordinary normal-form minors give a fixed exponent on the original beta. Proper spans, constants and zero-column projections are retained.

## 4. All local primitive patterns at five

Let m=n/2. The two Gaussian primes (2±i) remain inert in K/Q(i), so K tensor Q_5=B_field times B_field with B_field/Q_5 unramified of degree m and valuation ring B. For every I_j acquire c_j in I_j generating it at BOTH places above5. Sample in I_j/5I_j and test that Norm((c_j)I_j^(-1)) is not divisible by5; the success probability is (1-5^(-m))^2>1/2. The cofactor ideal is integral even when I_j is fractional. All failed samples, determinant tests and heights are charged. No norm-one or prescribed-norm property of c_j is required.

After writing y_j=c_j z_j locally, a word belongs to (1) exactly when the vector of r coordinates at EACH component has at least one unit. Thus the local source is a disjoint union of

    (2^r-1)^2 patterns, each specifying for every one of the2r variables
    either B^* or5B, with at least one B^* on each side.       (4)

The variables within a pattern are independent. All known column factors product_(j,gamma) gamma(c_j)^(E_(l,j,gamma)) are retained. At a selected output place, a raw column is a product of Frobenius monomials in these2r variables. For one variable on B^*, the exact ring-valued character module is acquired by residue-character class indicators and principal-unit finite closure. For a variable on all B, additionally close under multiplication by diag(5^(sum of its exponents)) and adjoin the value at0, with0^0=1. For the source5B, apply that same diagonal scaling to the all-B module. These are the prior finite-monoid/unit operations; they use no residue-field-size enumeration or factorization of5^m-1.

Hadamard products of the2r independent variable modules give the exact B-module for each pattern; sum the resulting modules over (4). This gives the complete primitive-source local module at the selected output place, and likewise at the other place. The all-unit pattern is present. For distinct raw columns, the unramified embedding change makes the physical coefficient module B^P. Translating every variable to1+5u and applying total-degree Newton differences shows that the all-unit module, hence the primitive module, contains5^nu B^P with nu=T+v_5(T!). Restore the column factors. Thus precision nu+1, plus actual transition-denominator precision, suffices. Numerical T rather than the number of physical variables controls this conductor. The Newton simplex is not enumerated.

At finite precision every unit/monoid closure has polynomially many strict module enlargements, measured by composition length; all failed closure tests and all patterns are charged. The pattern factor is at most4^r. Consequently the local work has cost4^r times a polynomial in n,r,P,T and original height. Units are never inverted on a5B stratum; all raw exponents there are nonnegative, and zero values are included exactly.

## 5. Global primitive module and ordinary descent

The source (1) is dense in the displayed local pattern union at5 and in the whole source at every other rational prime, by CRT in the actual ordinary basis. It contains a full affine residue coset modulo5L. The local conductor above gives5^nu V subset V^prim, and away5 the two modules agree. Their exact local congruence conditions inside the acquired V therefore give the global R-module V^prim by ordinary HNF preimages at5. Known fractional coordinate/column transitions add polynomial precision only. This is a finite5-primary modification, not a determinant-factorization step.

Close the raw multicharacter bank under the output Galois action, increasing its size by at most n. Every actual conjugate-expanded value row is fixed pointwise by T_tau(v)_(sigma,l)=tau(v_(tau^(-1)sigma,l)), even though the source and its ideals need not be Galois-stable. With Pi=(1/n)sum_tau T_tau and W the acquired JOINT R-module on (1), normalized trace Tr(R)/n=Z gives

    span_Z{Phi_hat(x):x in L^prim}=Pi(W)=W intersect Fix(T).  (5)

The average of sum a_i Phi_hat(x_i) has integer coefficients Tr(a_i)/n, so (5) is exact, including all dyadic congruences. HNF computes its image, and a written Q-linear projection then gives any declared mixed feature vector. Ordinary scalar-integrality duals and R-coefficient banks follow in the actual rational span. There is no promise that each module basis row is itself an evaluation at one source word.

## 6. Weighted energy features, cost and the precise expansion gate

An invariant rational quadratic reading has a Hermitian trace expression in the acquired K-coordinates. Its coefficients are acquired by rational linear algebra from the original Gram and mark. Expanding Tr(sum_(j,l) h_(jl) y_j bar(y_l))/n gives at most nr^2 raw multicharacters with written coefficients. This applies to the original positive energy and to any supplied invariant quadratic readings, without a canonical-unitary assumption. Therefore a bank of M written weighted-energy monomials of total energy degree at most D, times characters with an already priced raw expansion, expands into at most M(nr^2)^D times that declared character-expansion size. Close under output conjugation and use Sections3--5, applying the written coefficient projection only afterward.

For fixed r, D=O(log n), and raw feature count and numerical physical degree at most2^O(log^2 n), this is an expected classical2^O(log^2 n) beta^C complete ORDINARY value-module and coefficient-dual acquisition on (1), with an absolute original-height exponent C. It uses an input-derived pseudobasis and covers EVERY minimum of the ORIGINAL weighted marked lattice. All source-coordinate normalizations, height transports, unit/nonunit patterns and failed chart trials are paid.

The raw expansion requirement is essential. A relative norm of an arbitrary linear combination of r coordinates can expand into r^(n/2) terms; it is not silently a single multicharacter. Coordinatewise norms, coordinatewise Galois tags, and explicitly priced polynomial combinations are allowed. A different compressed reader for a dense linear-form norm must be supplied separately. This note also gives no arbitrary high-D compressed energy theorem, no profile-conditioned ordinary upgrade and no passing cap certificate. Acquiring a complete bank on a minimum-preserving source does not prove that the bank contains a useful relation or a small original-word recovery fiber.

The operative numerical-degree unary acquisition is [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md), SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b at immutable external revision b38bf819e05c667348b3c0bf98699c979a5eb679. It was fully read; its residue-character/partial-uniformizer mechanisms are credited, not claimed new. The elementary primitive-source argument and paired-unit finite patch were checked in [the direct two-unit-source companion](TWO_UNIT_SOURCE_MIXED_CHARACTER_BANKS_AND_FIRST_SHELL_COVERAGE.md), whose FULL-reviewed private precursor has SHA256 823908c6cf128c1fd15866e35fa2cb07d10b816136cbfb925b9b351fa264f1f4. Normalized-trace descent is reproduced in (5), with reviewed predecessor [normalized-trace descent](NORMALIZED_TRACE_DESCENT_FOR_ORDINARY_CHARACTER_VALUES.md), whose FULL-reviewed private precursor has SHA256 6e3c7c75799cecdd21a630c40819793e23ee94ef40e240ca31b4b5834c36cae2. Ideal inverses and splittings in Section2 are proved through their ordinary integer constraints; no ideal-principalization theorem is imported.

Author FULL saved-copy review is recorded after reading every line through(5), Sections1--6. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical execution.
