# Common integral coefficients for offset families and integer boxes

Analytical lemma, 10 December 2026. Root requested a fixed valid coefficient lattice for restricted multi-column offset families. The construction below is an exact application of the published additive translation theorem and its finite-graph/Newton alternative. It does not optimize an offset, prove a passing gate, or replace the separate joint-offset reader.

## 1. Written families and the actual common module

Let K be the given dyadic field of degree n, R=O_K, and let C=a+sum_(i=1)^s Z u_i be an actual ordinary affine source in K^r. Supply two Q-linear K-valued readings L_0,L_1, field elements b_0,v_1,...,v_k, and a positive integer D, all in the original written representation. For integer parameters t=(t_1,...,t_k), put

    X(x,t)=L_0(x),
    Y(x,t)=L_1(x)+b_0+sum_i v_i t_i/D.                         (1)

The perturbed-semilinear case is L_0(x)=x and L_1(x)=gamma sigma(x). Select p monomials X^a Y^b indexed by a written set S, with a+b<=h. Let T be their coordinatewise downward closure and M=|T|. Thus M<=binom(h+2,2); the endpoint set {(h,0),(0,h)} has M=2h+1. Numerical h,M and all input heights are charged.

For a parameter set A, define the ACTUAL ordinary value module and its ring span by

    V_A=span_Z{(X(x,t)^a Y(x,t)^b)_((a,b) in S):x in C,t in A},
    V_(A,R)=R V_A.                                           (2)

The desired common coefficient set is exactly

    Gamma_A={c in K^p:sum_(a,b) c_(a,b) X(x,t)^a Y(x,t)^b
                         belongs to R for all x in C,t in A}. (3)

In particular Gamma_A is the intersection of the complete coefficient sets at the individual parameters. It is not the intersection of selected numerical short-vector lists. Projection to S is performed on actual values before ring span and duality. If the K-value span is proper, return its full K-space of source identities and the finite R-dual on the actual quotient, with an exact section. Do not claim a finite full-rank coefficient lattice while retaining all scalar multiples of identities. When the selected bank has no common source identity, (3) is a full projective R-lattice of rank p.

## 2. All integer parameters with a written common denominator

For A=Z^k, use the ordinary affine source C times {1} times Z^k in K^(r+k+1). The fixed coordinate 1 makes (1) two ADDITIVE Q-linear field readings of this augmented source. Its ordinary rank is s+k. Apply [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md) to T, and then project to S and acquire (3) as in that theorem. The result is the COMPLETE common coefficient set for all integer parameters, not merely a valid sublattice of it.

A single positive integer c clears the coefficients of both readings at the augmented basepoint and all ordinary source generators. On the scaled features (cX)^a(cY)^b, each source or parameter increment has an integral binomial translation matrix. The theorem therefore applies without an integrality assumption on b_0,v_i or gamma. Reverse every column factor c^(a+b) exactly. The written denominator D enters through log D and the polynomial height of its degree-h powers; there is no loop over its numerical value.

The deterministic bit cost is polynomial in n,r,s+k,M,h+1 and the full written input length beta, with a fixed exponent on beta. It includes all ordinary/ring-span operations, exact images and coefficient duals. This proves a fixed common arithmetic interface even when the parameter set is infinite. It does not select a parameter or assert that the common lattice is as permissive as the lattice at a particular parameter.

## 3. Exact bounded boxes without enumerating their product

Now let A=product_i {r_i,r_i+1,...,r_i+L_i}, with written integer r_i and nonnegative integer L_i, given in binary. Empty boxes are handled directly. Shift b_0 by sum_i v_i r_i/D, so the remaining parameter ranges start at zero. Include the bit lengths of r_i,L_i in beta. Acquire the complete ordinary source-value module E_0 on C at the lower-endpoint parameter, using all M scaled features before projection.

Let U_i(j) be the integral translation matrix for increasing parameter i by j. It leaves the scaled X unchanged and adds the integral field element j c v_i/D to scaled Y. For each i define H_i=min(h,L_i) and compute

    E_i = sum_(j=0)^(H_i) U_i(j) E_(i-1),                    (4)

reducing by ordinary integer HNF after the sums. Every j used belongs to the actual parameter interval. If L_i<h, all values in that coordinate have been processed. If L_i>=h, each coordinate of U_i(j)w is a polynomial in the INTEGER j of degree at most h, for every fixed w. Integer Newton interpolation expresses its value at any integer j as an integer combination of its values at 0,...,h. Therefore the span in (4) is exactly the span using the whole interval 0,...,L_i. No inverse factorial or prime-modulus assumption is used.

Linearity permits (4) on a module basis even when that basis is not made of individual actual feature values. Induction shows that E_i is precisely the ordinary span of all source values with the first i parameter coordinates in their actual intervals and the rest at their lower endpoints. Thus E_k, after the declared output projection and scaling reversal, is EXACTLY V_A. The module operation uses at most k(h+1) translation images, not the product of the numerical interval lengths. No parameter box is enumerated.

For the height bound, the same integer Newton argument in the s original source coordinates says that source values are generated by z_i in {0,...,h}. After the parameter truncation, every needed actual feature value has each added parameter displacement between 0 and h. Their coordinates have bit length polynomial in n,r,s+k,h and beta, including h log D and the written lower endpoints. These actual-grid values need not be enumerated: they bound all relevant minors. Every E_i is generated by such values and has rank at most nM. Canonical HNF/minor bounds therefore reset its basis height to a polynomial with a FIXED original-beta exponent at every layer. This is not an iteration of a height exponent through k normal-form calls. Translation matrices, failed membership computations if used, rational projection, ring span and duality have the same bound.

Consequently the bounded-box algorithm also costs polynomial(n,r,s+k,M,h+1,beta), independently of the box's cardinality. If every L_i>=h, its value module agrees with that for all integer parameters in the same shifted D^(-1) grid. If some intervals are shorter, the exact box module can be smaller and its common coefficient set more permissive. Neither statement says that any coefficient passes a continuous-reference bound.

## 4. Denominator and optimization boundary

This lemma covers a WRITTEN common denominator D. Embedding a finite written parameter list in such a grid gives a common VALID coefficient set for the list; it does not assert equality with the more permissive dual of an arbitrary nonrectangular list. The lemma does not acquire a common full-rank coefficient lattice for all rational parameters of unrestricted denominator. Even for the single reading Y=t and the bank {1,Y}, demanding c_0+c_1 t in R for every rational t forces c_1=0 and c_0 in R. Indeed a nonzero c_1/q cannot remain integral for arbitrarily large rational-prime denominators q. Replacing the written common denominator by the least common multiple of every possible binary-bounded denominator can itself have exponential bit length; that operation is not included in the bound.

The common set Gamma_A is valid at each named grid parameter and can be used as a fixed coefficient sublattice there, with its ACTUAL reference metric. It is not automatically valid at a real-algebraic optimizer or at a rational witness whose denominator does not divide the declared D. A continuous search followed by such a witness must retain its own arithmetic guarantee or recompute the parameter-specific lattice. In the separate joint-offset construction, parameters remain integer source variables throughout, so this issue does not arise.

Exact prior: the full published [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 `1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811`, supplies the downward closure, integral translation matrices, complete ordinary value span and identity/dual representation. Its final finite-graph/Newton alternative already replaces a rectangular source grid by sums of translation images. Equation (4) is that same operation for a separately declared bounded parameter box, with short intervals kept exact. The frozen affine-bank parent, SHA256 `d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a`, and sparse corollary, SHA256 `14eca9b96a5cdcda064cd8de7faeb3e212d523662a8288cd4f0e4f06f6b636f6`, supply the intended bank and separately paid original reader. All three remain unchanged. This is a parameter-family composition of inherited acquisition, not a new closure algorithm or a uniform passing theorem.

Related bundled sources: [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md), [sparse high degree perturbed binary banks](SPARSE_HIGH_DEGREE_PERTURBED_BINARY_BANKS.md).

Provenance: the reviewed private precursor has SHA256 `d6056184ea3db6b7e32d39a46490cff7858dde62570522266db32a9068b5e13b`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
