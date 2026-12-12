# Mixed signed-code/tag modules at a unary split-prime pole

Research audit, 2026-12-09. Root proposed the low-bidegree pole comparison and negative Newton-simplex bound; proof auditor derived the local coefficient and energy-image statements, with Socratic peer checking smooth completion including the zero tag. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution is used.

## 1. Actual source, bank and precise assertions

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)], and p an odd completely split prime with a supplied primitive 2n-th root a in F_p. Write x=sum_(j=0)^(n-1) x_j zeta^j, q(x)=sum_j x_j^2, tau=sigma_(-3), and W(x)=x^3 tau(x). The unary pole is C={x in R:x(a)=c}, where c=(1-a)^(-1) in F_p; its homogeneous prime is P={x:x(a)=0}. In particular c is nonzero, C is nonempty, and pR is contained in P. Set M>=2 to be any integer and use the signed code ell(x)=sum_(j=0)^(n-2) M^j x_j-M^(n-1)x_(n-1). M may vanish modulo p; no size comparison between M and p is assumed.

For a source A and nonnegative numerical degrees d,D, define its complete coefficient module in the written rectangle by

    M_A(d,D)={F in K[S,Y]:deg_S F<=d, deg_Y F<=D,
                         F(ell(x),W(x)) in R for every x in A}.
    h_p=1+(p-1)/gcd(3,p-1) >= 1+(p-1)/3.                 (1)

Section 3 proves M_C(d,D)=M_R(d,D) whenever d<p and D<h_p. It also proves that every coefficient of either module is integral at every place over p. Section 4 gives the corresponding raw bank P_0(Z,S,Y), evaluated at (q,ell,W), when n>=16 and each of deg_Z,deg_S is <p and deg_Y<h_p. These are WHOLE unbounded source statements. They require neither a strict-win promise nor a tall-prime bound, and do not identify an occupied cap or a first filtration scale.

Section 5 permits arbitrary degree in Z BEFORE substituting q=B. It proves only the stated defect-p coefficient restriction on the final image; it gives no other-prime integrality or equality of global image modules. Section 6 treats the full oriented ball and, under the separate signed recession hypotheses, a separated supremum on the full sphere. Proper cuts and exact-grade arithmetic are not silently included.

## 2. A signed row independent of every three evaluation rows

For b in F_p put e(b)=(1,b,...,b^(n-1)). If b_1,...,b_t are distinct primitive 2n-th roots and t<=3, the signed row l=(1,M,...,M^(n-2),-M^(n-1)) is not in their F_p-span. If M differs from all b_i, the first t+1 coordinates give the nonzero Vandermonde determinant on M,b_1,...,b_t, including when M=0. If M=b_i, the first t coordinates force the unique representation e(M) with coefficient one and all other coefficients zero. The final coordinate then requires -M^(n-1)=M^(n-1), impossible since p is odd and M is nonzero in this case. These prefix coordinates exist because t+1<=n-1. Thus any values of at most three distinct evaluation coordinates and any value of ell are jointly attainable. The same argument over K gives independence of ell, x and tau(x) as K-linear forms in the formal coefficient variables.

Fix an output prime Q_b over p, corresponding to evaluation at a primitive root b. Put t_b=x(b) and u_b=x(b^(-3)). The two evaluation rows are distinct: equality would imply b^4=1, whereas b has order 2n>=16. The tag residue at Q_b is t_b^3 u_b. The pole fixes the additional row x(a)=c.

If a is neither b nor b^(-3), set t_b=1 and u_b=y; if a=b, set u_b=y/c^3. Both choices attain every y in F_p. In the remaining case a=b^(-3), the attainable set is A_b=c{t^3:t in F_p}, of size h_p, including zero. In every case select a subset A_b of size h_p, retaining zero if desired. The preceding row independence lets ell have ANY value independently. Therefore

    {(ell(x) mod p, W(x) mod Q_b):x in C}=F_p times A'_b,
    with |A'_b|>=h_p.                                   (2)

Only the displayed lower bound is needed. At the exceptional prime the tag need not be surjective onto its value ideal. Every residue vector with x(a)=c has an actual lift in C by ordinary coefficient lifting; no size-p search is used in this existence proof.

## 3. Whole-source equality and coefficient valuations

Suppose F is integral on C but some coefficient has negative valuation at Q_b. Since p splits completely, p is a uniformizer there. Multiply F by the least positive power p^m making all its coefficients Q_b-integral. Its reduction is a NONZERO polynomial over F_p. For every actual x in C, p^m F(ell(x),W(x)) is zero modulo Q_b. By (2), the reduced polynomial vanishes on F_p times A'_b. A polynomial of S-degree <p and Y-degree <h_p cannot do so unless zero: specialize at each tag node, use the p scalar roots, then use the h_p tag roots for each scalar coefficient. This contradiction proves coefficient integrality at Q_b, for every b.

For any rational prime l different from p, choose x_0 in C. The subset x_0+pR is contained in C and is dense in R tensor Z_l. Polynomial evaluation is continuous, and R tensor Z_l is closed in K tensor Q_l. Thus integrality on C implies integrality on all of R at every place over l. At p, the coefficient integrality already proved implies integrality on all of R because ell and W are integral there. Taking all finite places proves F is integral on R. The reverse implication uses C subset R. This proves (1)'s whole-source equality, including arbitrary K-coefficients and noncoordinate subspaces contained in the rectangle.

Equivalently, the complete R-value modules for a fixed finite bank in this rectangle agree by value/dual biduality on their actual K-span, with formal identities represented separately. These R-modules are finitely generated ordinary lattices after fixed denominator clearing; this does not assert equality of the smaller ordinary Z-spans without R-closure. The assertion is not equality of capped spans, actual short generating witnesses or metrics.

## 4. Retaining the raw quadratic variable

Assume now n>=16. In split coordinates v_b=x(b), the coefficient quadratic has the exact local expression q=(1/n) sum_b v_b v_(b^(-1)). Its matrix is nondegenerate modulo p because p does not divide n. Fix the pole coordinate and the two tag coordinates as in Section 2, at most three distinct coordinates in all. Restriction of a quadratic form to codimension k loses at most 2k of its rank: complete these constraints to linear coordinates and delete k rows and columns of the Gram matrix. The remaining quadratic part has rank at least n-6. Signed-row independence lets us impose an arbitrary exact ell-value by eliminating one further coordinate with a unit pivot, lowering rank by at most two more. The residual affine quadratic has rank at least n-8>=3, uniformly in all pinned values. Its affine constant and linear terms are retained.

Every affine quadratic over an odd finite field with quadratic rank at least three represents every scalar at a regular point. If its radical supports a nonzero linear term, use that coordinate. Otherwise complete the square on a nondegenerate complement. A nondegenerate diagonal ternary form is isotropic: set its third coordinate to one and intersect the two square-multiple sets of size (p+1)/2 for the required binary equation. A nonzero isotropic vector gives a hyperbolic plane. Setting one hyperbolic coordinate to one attains every level with a nonzero derivative in the other. This also proves regularity for zero or translated target levels.

Consequently, at every output Q_b the actual pole residues of (q,ell,W) contain F_p times F_p times A'_b. The primitive-coefficient reduction from Section 3 applies successively in the three variables. For any finite bounds d_q,d_S,D with d_q<p, d_S<p and D<h_p,

    {P_0 in K[Z,S,Y]:the displayed individual degrees are bounded,
       P_0(q(x),ell(x),W(x)) in R for all x in C}
     ={the same polynomials integral for all x in R}.     (3)

Every coefficient is p-integral. The other-prime argument is again density of x_0+pR, now evaluated through the quadratic as well. This is a raw three-variable statement BEFORE any exact-energy substitution. In particular (3) does not remove the possible dyadic gain of retaining q and then taking an actual image on q=B.

## 5. Exact-energy image at the defect prime, at all p-adic depths

Continue with n>=16 and fix a rational B in Z_p. Work at one output Q_b; identify its completion with Q_p. In R tensor Z_p choose the Hensel lift xi_a of a and set the pole coordinate exactly to c_hat=(1-xi_a)^(-1). This lies in the p-adic closure C_p={v:v_a congruent to c mod p} of C. All evaluation coordinates and the code row have coefficients in Z_p. The nonzero row minors from Section 2 remain units.

There is a FIXED set of h_p tag nodes y_i in Z_p, with pairwise different residues and with y_0=0, such that for EVERY exact s in Z_p and EVERY node y_i there is x in C_p with

    q(x)=B, ell(x)=s, W(x)_(Q_b)=y_i.                    (4)

To prove this, if the pole does not fix the tag's second factor, its first factor is either the unit c_hat or a freely chosen unit1; set the second factor to y_i divided by its cube. Any chosen distinct-residue nodes, including zero, work. If the pole fixes the second factor, choose representatives t_i in Z_p for distinct cube residues and set y_i=c_hat t_i^3, taking t_0=0. Fix those tag coordinates. Impose ell=s exactly using a unit pivot. The residual quadratic matrix still has rank at least n-8 modulo p. The regular-point lemma supplies a solution of q=B modulo p with a unit partial derivative. Hensel lift that free coordinate while fixing the others and maintaining the exact eliminated linear equation. This attains (4) without changing any tag coordinate. The zero node is an EXACT zero factor, so no false claim that cubes cover a neighborhood of zero is needed. At a nonzero cube node, p!=3 also gives all nearby tag values by the usual unit-derivative cube lift, but the proof requires only the fixed nodes.

Let P_0(Z,S,Y) have arbitrary finite Z-degree and be R-valued on the WHOLE original C. By density and continuity it is integral on C_p. Set F_B(S,Y)=P_0(B,S,Y) and suppose its FINAL Y-degree D is <h_p; no degree bound on P_0 in Z is imposed. Write F_B=sum_(j=0)^D A_j(S)Y^j. For every s in Z_p, (4) makes F_B(s,y_i) integral. Choose D+1 of the fixed nodes. Their Vandermonde determinant is a p-adic unit, so

    A_j(s) in Z_p for every s in Z_p and every j.
    Hence A_j belongs to Int(Z_p,Z_p).
    If additionally deg_S F_B<p, ALL coefficients of F_B
    are integral at Q_b.                                (5)

The last implication uses the Newton basis: the binomial coefficients of an integer-valued polynomial on Z_p are successive integral finite differences, and i! is a unit when i<p. Equivalently, use p scalar residue nodes and primitive coefficient reduction. The argument works at every Q_b over p. Statement (5) controls arbitrarily high p-adic denominators, not just reduction modulo p, and allows cancellations lowering the final degrees after substitution.

This is only a NECESSARY restriction on the actual global image of integral lifts. It neither makes F_B integral at other primes nor asserts that every locally admissible F_B has an integral global lift. It does not identify the final global image module with a direct (ell,W) module. The p-adic points in (4) need not be global words on the exact shell. The same necessary conclusion holds for any other global source whose p-adic closure contains these points, but no such density is inferred for a real cap or arbitrary same-prime restriction. A finite congruence at primes other than p is harmless only when its actual nonempty-source/density premise is supplied.

## 6. Negative Newton simplex on the full oriented ball

Let O be the original all-orbit oriented region, defined by every prefix and suffix sum of length j being <=j/2. It contains the entire negative coefficient orthant. For a real bound B>=0 and an integer T>=0 with T^2<=B, all nodes

    x=-alpha, alpha in Z_(>=0)^n, sum_j alpha_j<=T        (6)

belong to O intersect {q<=B}, since sum alpha_j^2<=(sum alpha_j)^2. They are unisolvent for formal polynomials in the n coefficient variables of TOTAL degree <=T over K. Indeed use the basis product_j binom(-x_j,alpha_j), ordered by total degree and then any fixed ordering. At the node -beta a basis element vanishes unless alpha is componentwise <=beta; at equal total degree this forces alpha=beta and its value is1. The evaluation matrix is triangular with unit diagonal. This is a proof using a finite simplex, not an algorithm enumerating its potentially large set of nodes.

Let F be NONZERO in the rectangle of Section 3, and let G(x)=F(ell(x),W(x)). Then G is a nonzero physical polynomial. Independence of the three linear forms ell,x,tau(x) makes their map onto K^3 surjective; setting the second form to1 lets x^3 tau(x) take any third target, so no nonzero polynomial F becomes an identity. Its physical degree T is at most d+4D. Integrality on C implies integrality on R by Section 3. If a strict continuous certificate on the FULL oriented ball asserts

    sup_(x in O, q(x)<=B) product_(sigma:K->C)
                           |sigma(G)(x)| <1,
    then necessarily T>=floor(sqrt(B))+1.                (7)

Here sigma acts on the formal polynomial coefficients, leaving the real coefficient vector x fixed. At an integer node, the product is the absolute field norm of G(x), hence a nonnegative integer. If T^2<=B, every value on (6) must be zero; unisolvence contradicts G nonzero. The same conclusion holds under the stronger uniform all-embedding strict bound. There is no factor n in the sufficient radius T^2.

The identical simplex argument applies to a raw P_0 from Section 4 at its actual physical degree, at most 2d_q+d_S+4D. For n>=16 a nonzero P_0 is not a physical identity: after fixing the independent linear forms ell,x,tau(x), the restricted q has rank at least n-6>0 over K. Over an algebraic closure it takes every value, so the map (q,ell,W) is dominant. Alternatively the simplex claim may always be stated directly for a nonzero physical polynomial. It does NOT apply to an energy-image F_B merely because Section 5 proves p-integrality; other-prime denominators could remain.

For n>=32 and M>=4n, the published signed recession construction preserves ell and the four real Fourier readings of sigma(x),sigma(tau(x)) at each embedding. Their image on O intersect {q=B} equals their image on O intersect {q<=B}. Therefore the supremum of EACH |sigma(G)| agrees on the two references for G=F(ell,W). If the product of these separate embedding suprema on the sphere is <1, (7) follows. In particular a uniform all-embedding sphere bound <1 is excluded at the same degrees. This transfer does NOT identify the two suprema of the JOINT POINTWISE field norm: different embeddings can require different recession directions. Nor does it preserve a varying raw q or Q_iso on the ball. An exact-energy substitution or proper reading cut must retain its own arithmetic and geometric hypotheses.

## 7. Written costs, antecedents and scope

These are exact structural statements for a SUPPLIED split prime/root and written code/bank; no prime generation, minimum, occupied shell or coefficient relation is supplied by them. Field and residue coordinates, signed rows, independent minors and coefficient ideal/valuation tests use polynomial work in n, numerical bank degrees/size and ORIGINAL written bit height, including log p and log M, with an absolute fixed exponent on that height. The n split roots are powers of the supplied a. No loop through p residues, all p-adic precisions, the negative simplex or a numerical cap is part of the claim. The arbitrary p-adic completions in Section 5 are used only in a continuity argument and are not returned as finite global witnesses. A pre-existing complete coefficient-module acquisition or supplied-polynomial decoder retains its own bank-rank, numerical-degree, failure and output costs; no new reader or global SVP algorithm is asserted here.

The local rank/regular-point mechanism is inherited from [SPLIT_PRIME_QUADRATIC_TAG_PRODUCT](SPLIT_PRIME_QUADRATIC_TAG_PRODUCT.md) and its [exact-score extension](SPLIT_PRIME_PRODUCTS_ON_EXACT_SCORE_FIBERS.md). The added points are the signed-row independence uniform in M, the fixed nonzero pole's cube-image threshold, whole-source comparison with R, and the final-image fixed-node argument allowing arbitrary energy degree and an exact zero tag.

The sphere transfer uses [SIGNED_BASE_ENCODER_ORBIT_RECESSION](SIGNED_BASE_ENCODER_ORBIT_RECESSION.md), with its stated original Euclidean coordinates and per-embedding gate. The scalar predecessor [SIGNED_CODE_STRIPS_AND_INPUT_ONLY_CAP](SIGNED_CODE_STRIPS_AND_INPUT_ONLY_CAP.md) supplies the input-only strict-win cap and scalar interval comparison; neither its promise nor its cap is needed for (1)--(5). The simplex unisolvence sharpens the elementary full-ball node bound for this mixed bank. The difference between retained energy images and direct source modules remains essential, as in [ENERGY_RETAINING_EXACT_SCORE_IMAGE_READOUT](ENERGY_RETAINING_EXACT_SCORE_IMAGE_READOUT.md).

The pole setup also appears in the unpublished, unbundled concurrent manuscript `research-audits/dyadic-single-row/FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md`, read at SHA9331b96eab77300b6fb60cc13e44cfb26877042bd2589d2eec7709751cbaa868. Only its displayed unary coset and orientation definitions are used, both reproduced here; no external compiler, sampler, numerical example or coverage theorem is imported. This note proves a limitation for the specified WHOLE-source low-degree rectangles and full real references, not for proper cuts, other-prime divisions, larger degrees, actual capped modules or arbitrary mixed-bank acquisition.

All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
