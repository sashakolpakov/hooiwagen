# Real-algebraic optimization of quadratic references for determinant-based equations

Constructive derivation, 10 December 2026. Root requested optimization of the already acquired low-rank reference family; proof_audit derives the exact rational-function, real-algebraic and extraction bounds. This is a complete search for the specified sufficient determinant gate, including rational weights. It does not assert that every input has a passing minimum-bearing branch, and it does not optimize rational Gram content or unit-shell existence.

## 1. Fixed actual arithmetic and a small parameter family

Use the canonical unitary source and its rational physical power-basis chart from the reviewed reference-moment note. In that chart q0(x)=x^t x. A fixed branch has k written rational quadratic cuts Q_i(x)<=0 and contains the original words assigned to that branch. Its reference family is

    A(lambda)=I+sum_i lambda_i Q_i,   lambda_i>=0, A(lambda)>0.

Every original branch word with q0(x)<=B lies in x^t A(lambda)x<=B. B>0 is written rational. A finite portfolio of branches costs the sum of the searches below, including all empty or unsuccessful branches. The same construction applies to any fixed rational physical chart with these paid compact base moments; it is not a claim of efficient generic dense moments for an arbitrary unrelated base covariance.

Supply homogeneous Galois columns of common numerical physical degree T>=1, together with an ACTUAL acquired R-valued coefficient lattice Gamma, R=Z[zeta_(2n)], on their function space. Remove known global polynomial identities using the actual image lattice and explicit original lifts, if needed. Let the remaining K-dimension be p and ordinary dimension d=np. The ordinary basis, mark, field coefficients and their written heights are part of the input. No free projection, saturation, ideal principalization or uncapped-to-capped value-module replacement is made. For distinct homogeneous binary dense characters, the inherited nonidentity theorem already gives this positive function space.

Put H_lambda(F)=E q0(F(x)), with the ellipsoid-sphere reference transported from the uniform sphere by sqrt(B) A(lambda)^(-1/2). The earlier homogeneous reproducing bound gives, on the full ellipsoid ball and the full real coefficient space,

    q0(F(x)) <= kappa H_lambda(F),
    kappa=binom(n+T-1,T).                                    (1)

A smaller proved rational constant independent of lambda can replace kappa. All logarithms of input numerators and denominators are charged. Multiplication of the OUTPUT F by zeta preserves q0 pointwise, so H_lambda is a marked R-metric for EVERY positive A(lambda). The source ellipsoid need not be invariant under x->zeta x. This distinction is what permits the primary marked algorithms below without averaging the reference.

## 2. A common polynomial denominator and its degree

Let U be a fixed rational n-by-r basis for the sum of the images of all Q_i. For the rank-two cuts, r<=2k. Put S=U^t U. When r>0, acquire symmetric rational r-by-r matrices D_i with Q_i=U D_i U^t, and set D(lambda)=sum_i lambda_i D_i. Then

    R(lambda)=S+S D(lambda) S,
    Delta(lambda)=det(I+D(lambda)S)=det R(lambda)/det S,
    C(lambda)=-adj(I+D(lambda)S) D(lambda)/Delta(lambda),
    A(lambda)^(-1)=I+U C(lambda) U^t.                       (2)

The numerator matrix of C has degree at most r and is symmetric as a rational function. Delta has degree at most r, is positive whenever A>0, and Delta(0)=1. Positivity of A is equivalent to positivity of R: on the Euclidean orthogonal complement of im U the form is the identity. Thus r strict leading-principal-minor tests, of degrees at most 1,...,r, suffice. This avoids introducing matrix-factor variables. If r=0, the reference is constant and all parameter optimization below is unnecessary.

The formal rank-r Wick calculation of the preceding note gives every degree-2T Gaussian pairing as a polynomial of degree at most T in the entries of C. Its base-embedding contractions are independent of lambda. Clearing denominators to the common Delta^T, taking the fixed radial factor B^T/product_{j=0}^{T-1}(n+2j), and transporting to the ACTUAL ordinary Gamma basis gives

    Gram(H_lambda)=N(lambda)/Delta(lambda)^T,
    deg N_ab <= rT.                                         (3)

All entries of N are rational polynomials in the k weights. No physical expansion in n variables is needed: there are S_T=binom(2T+r,r) formal Wick states. Rational polynomial arithmetic in lambda computes them and (3). In particular det N is an explicitly acquired polynomial of degree at most rTd; it can be formed by a division-free determinant algorithm, without a list of permutations or division by a possibly zero symbolic pivot.

Set D_*=max(2,rTd), Omega=binom(D_*+k,k). The complete polynomial construction has cost polynomial in n,p,d,T,S_T,Omega and the written input height, with an absolute exponent on that height. Positive common-denominator clearing makes all defining polynomials integral. Their coefficient bit length tau is bounded by poly(n,d,k,r,T)*(beta+1), for an absolute polynomial, where beta includes the ACTUAL Gamma basis, chart, cuts and B. To see the fixed height dependence, first clear the finitely many input denominators, then note that Wick products have at most T covariance factors and the final determinant has d factors. Factorial and convolution counts contribute logarithms polynomial in the numerical degrees; they do not exponentiate beta. The same assertion follows by fraction-free linear algebra for the fixed chart and module intersections. All expanded lambda coefficients, not just an arithmetic-circuit description of uncontrolled degree, are paid.

## 3. An exact rational-weight search

For either of the positive constants C0 specified in Section 4, define

    f_C0(lambda)=Delta(lambda)^(Td)-C0^d det N(lambda).       (4)

This has degree at most rTd. On the positive-reference domain, f_C0>0 is exactly C0 detGram(H_lambda)^(1/d)<1. Only integer powers and rational coefficients occur; the normalized determinant is not introduced as an algebraic variable.

Search the strict system

    lambda_i>0 (1<=i<=k),
    every leading principal minor of R(lambda)>0,
    f_C0(lambda)>0.                                         (5)

It has s_*=k+r+1 polynomials, degree at most D_*, after positive denominator clearing. Replacing lambda>=0 by lambda>0 LOSES NO feasible point for this strict determinant question: at any finite feasible nonnegative lambda, positivity and f_C0>0 persist in an open neighborhood, so all zero coordinates can be perturbed slightly positive. No additional equality constraints on the weights are allowed in this reduction. Such constraints would require a separate chart/rational-point analysis.

Use the open-semialgebraic rational-point algorithm. Its imported contract for s polynomials of degree at most D and integer coefficient bits at most tau in k variables is: decide nonemptiness of a strict-inequality Boolean formula and, if nonempty, return a rational point in tau^{O(1)} s^{k+1} D^{O(k)} bit operations, with coordinate bit lengths at most tau D^{O(k)}. This is the open-set routine in Safey El Din--Zhi, Proposition 2.5 and Corollary 2.6, derived there from Basu--Pollack--Roy sign sampling and univariate root isolation. No convexity assumption is needed for this open-set routine; the paper's more general convex rational-feasibility theorem is not used. [Precise open-set contract, Section 2.1](https://arxiv.org/pdf/0910.2973v1) · [Basu survey, Theorems 2.15-2.16](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf)

Consequently (5) is decided classically within

    tau^{O(1)} s_*^(k+1) D_*^{O(k)},
    bitlength(lambda_i^*) <= tau D_*^{O(k)}.                 (6)

This includes unbounded parameter domains and arbitrarily narrow open feasible regions; no numerical mesh with inverse-margin cost is assumed. The returned rational weights, positivity and (4) are checked exactly. If infeasible, the result says only that THIS strict whole-determinant sufficient gate fails throughout the declared family. It is not a failure certificate for all metrics, for the true minimum slope, or for exact SVP. Equality at the threshold does not pass. When k=0, evaluate the fixed rational test directly.

## 4. A nonzero equation from a passing determinant test

First take C0=kappa*(16d)^2. The primary factor Phi_d is at most 16d. Theorem B(b) returns a nonzero coefficient y with

    H_lambda(y) <= (16d)^2 nd_min(Gamma,H_lambda)^2
                <= (16d)^2 detGram(H_lambda)^(1/d).

Thus (4) implies q0(F_y(x))<1 for every eligible source word in the reference. F_y(x) is in R by ACTUAL coefficient integrality. Since q0 on R is the ordinary squared coefficient norm, F_y(x)=0 as a FIELD ELEMENT. No trace-only implication is used. The output norm inequality can also be verified with rational arithmetic, and any recognized failed primary call is retried or reported honestly.

A stronger version is ALREADY supplied by the published canonical zero-prefix theorem. Take instead C0=kappa in exactly the same search. Let M be the first nonzero canonical semistable term, with length-scale nu(M)=covol(M)^(1/rank_Z M). Then nu(M)^2<=detGram(H_lambda)^(1/d). Suppose evaluation at an eligible x were nonzero on M. Its saturated R-kernel has K-codimension one. Semistability and exact covolume multiplicativity imply that its rank-one orthogonal quotient has normalized covolume at most nu(M). The image is a nonzero ideal J contained in R, whose q0 normalized covolume is at least one. The descended evaluation has operator norm at most sqrt(kappa), hence

    1 <= nu(J) <= sqrt(kappa) nu(M),

contradicting (4). Therefore EVERY element of M evaluates to zero simultaneously at every eligible x. Acquire M by primary Corollary 9.9 and select any nonzero ordinary basis vector with its actual original lift. This version has NO Phi loss and does not require that basis vector to be short. It is a new parameter-search composition with the prior prefix rule, not a new proof or acquisition primitive for that rule.

The whole determinant is only a sufficient upper bound for nd_min. Infeasibility of either version of (4) does not rule out a passing first slope at some weights. We do not describe the varying HN strata by a finite polynomial list or optimize over unknown integer sublattices. Likewise no continuous real optimization of rational Gram gcd or arithmetic unit shells is inferred.

For the identity-free homogeneous binary bank in the primal reader note, every nonzero coefficient gives a nonzero homogeneous binary field polynomial. Its complete original reader has at most h*n/2 Gaussian lines per equation and checks every false root, source membership and original grade. If one feasible branch contains an original minimum, this reader returns a global original minimum; all reader cost is added, and there is no root-selection probability. For a general bank, a complete reader is a separate supplied contract. Nonidentity alone is not a reader.

If a known bad K-subspace W contains unusable equations, a whole determinant gate alone does not force the first term outside W. One valid option is a written admissible K-subspace V with V intersect W=0 and the ACTUAL lattice Gamma intersect V, whose own Gram is optimized as above. Another is a separately established prefix-dimension bound from the prior theorem. A quotient with an unpriced lift is not substituted. The homogeneous physical-identity quotient at the beginning removes only identities actually acquired, not unknown source-grade identities.

## 5. Large banks through actual homogeneous blocks

The total bank need not have small R-rank if it has an explicitly priced decomposition into small homogeneous subbanks with their own useful readers. In particular, on the whole original source, input multiplication x->zeta x preserves Gamma. For character columns phi_j, write phi_j(zeta x)=zeta^(w_j) phi_j(x). Group equal w_j modulo 2n and restrict to V_w. Acquire Gamma_w=Gamma intersect V_w by ordinary integer kernels in the supplied full basis. This is an intersection, not the rational character projector applied for free. Each block remains R-stable under OUTPUT multiplication and has the inherited metric invariance even though the source ellipsoid is not invariant.

Run the parameter search and extraction separately on each nonzero block, using its own dimension d_w=np_w and determinant. No comparison between global determinant and block determinants, or free gluing-index factor, is needed. Each treated block must have a common physical degree; if necessary group additionally by that degree and price the resulting intersections. Total bank acquisition, all intersections, all unsuccessful blocks and every associated reader are charged. This also applies to a declared portfolio of other actual admissible subbanks.

For one rank-p extraction, primary B(b) has cost exp(O((p+1)^4 log^2(2n)+(p+1)^8)) times an absolute fixed power of the evaluated input bits. Corollary 9.9 has the same form with p in place of p+1. The rational-witness bound (6), substitution in (3), and subsequent normal forms keep those input bits within a quasipolynomial factor times a fixed polynomial in the ORIGINAL written height. Definition 9.8 permits recognized failure with probability at most one half per bounded call. Repeat O(log(q/epsilon)) times for q paid calls and total failure at most epsilon, or use expected Las Vegas retries. Reader errors are budgeted separately.

If k=O(log n), r<=2k, numerical T and total written columns are quasipolynomial, and every processed p is polylogarithmic, then S_T, Omega, (6), the witness height and the extraction calls are all general quasipolynomial in n with fixed original-height exponent. With polynomial numerical degrees/columns and bounded p, the displayed construction and search have the strict exp(O(log^2 n)) regime. A superpolynomial numerical T or growing polylogarithmic p need not retain that strict exponent. Merely writing a polynomial-size bank with polynomial R-rank does not make the generic marked call quasipolynomial; small actual processed ranks are essential to this route.

The constructive outcome is an exact decision and rational certificate for a continuous family of sufficient equation gates, followed by an actual nonzero equation and its supplied original reader whenever the gate passes. The remaining global quantifier is whether an affordable input-generated branch/subbank portfolio has a passing minimum-bearing member. No assertion that such a member always exists is made.

## 6. Operative sources and review scope

The immediate reference proof is [disjunctive original reading cuts and low rank dense moments](DISJUNCTIVE_ORIGINAL_READING_CUTS_AND_LOW_RANK_DENSE_MOMENTS.md), reviewed private-precursor SHA256 44e0fd3a9307c48e9b684877260c2f7ee146a451fea357f5a019090df8c16ce6, freshly reread in full. The local real-parameter antecedent [real parameter families near an original shortest word](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/REAL_PARAMETER_FAMILIES_NEAR_AN_ORIGINAL_SHORTEST_WORD.md), SHA256 d69d1e2c3a99b6d6602ebb2646856f6083ec569a0bb0b22385685fd2c8c4acc1, was freshly read in full; its physical-grid application is distinct from the direct strict rational-weight sampling here. The two real-algebraic contracts cited in Section 3 were opened and their operative statements read directly; no fresh full proof certification of those imported algorithms is asserted.

The prior no-Phi rule is [canonical low slope prefixes and affine label decoding](CANONICAL_LOW_SLOPE_PREFIXES_AND_AFFINE_LABEL_DECODING.md), SHA256 6021e41fb0bbbdcf757bf41a048758096181d6b195a5e754354c4a90fc7adde9, Sections 1-2 freshly reread with the retained full prior. The R-valued reader contract is [primal integral content and single field equation readout](PRIMAL_INTEGRAL_CONTENT_AND_SINGLE_FIELD_EQUATION_READOUT.md), SHA256 c399b2cf1493b69d96f08da6ab98ab8f5df1c467eaff9bb0a6bb1e78d149dc24, retained full proof and publication-delta review. [Primary Theorem B(b), Definition 9.8, complete Corollary 9.9 proof and Corollary 9.11](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) were freshly read in text SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. The permitted primary sampler discharges the stated Sampler hypothesis with its charged quantum calls.

Reviewed private precursor of this note: SHA256 `88f95ceb8abea6f1643de802fb8ac48e8de14a977f1fdc07a3c31d836d0164ed`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
