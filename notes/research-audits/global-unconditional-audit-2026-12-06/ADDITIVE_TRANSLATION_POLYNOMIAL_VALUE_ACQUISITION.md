# Complete polynomial values on a written additive affine source

Research audit, 9 December 2026. All four full working-copy analytical reviews through (10), Sections 1–5: PASS (author/socratic peer, root, proof auditor, results auditor), including both saved precision/prior-credit deltas. All four full final source-copy reviews: PASS. This is an UNCAPPED value-module acquisition theorem. No mathematical execution or implementation benchmark accompanies it.

## 1. Input and charged feature closure

Let K=Q(zeta_(2n)), O=Z[zeta_(2n)], with dyadic n>=4. Only an explicitly given integral basis of O is used. Supply an additive affine source

    A=a+Lambda,  Lambda=sum_(i=1)^s Z u_i subset K^r,            (1)

by an ordinary rational lattice basis, allowing s=0 and rank-deficient Lambda. Supply ell additive Q-linear readings L_j:K^r->K by exact rational matrices, and P monomials

    f_v(x)=product_(j=1)^ell L_j(x)^v_j, v in S, |v|<=D.        (2)

Galois conjugates are allowed readings. Numerical D is charged. Constant monomials use 0^0=1. Known fractional linear combinations of these columns can be applied after acquisition; an empty requested bank is immediate.

Let T be the union of the coordinatewise boxes {w:0<=w<=v}, v in S. It contains the zero exponent. Write M=|T|. Then

    M<=binomial(D+ell,ell)<= (D+1)^ell.                        (3)

This written downward closure and its translation matrices are charged. Choose one positive rational integer c clearing every denominator of L_j(a) and L_j(u_i) in O. Put y_j(x)=c L_j(x). The monomial column v(x)=(product_j y_j(x)^w_j)_(w in T) belongs to O^M for every x in A and has constant coordinate1.

The primary output is the ordinary integer module

    V_Z=span_Z{v(x):x in A},                                  (4)

with an actual finite source-point generating list. This retains congruences that would be lost by immediately taking an O-span. Ordinary coordinates in the fixed integral basis of O identify O^M with Z^(nM). The O-span can be acquired afterward by multiplying its generators by that basis. Projecting to S and multiplying coordinate v by c^(-|v|) gives the EXACT requested original value module; this rational diagonal transport is retained, not discarded as a normalization. Known output linear maps are applied to these lattices with their written heights charged.

## 2. Integral translation matrices

For h in O^ell define the M-by-M K-matrix

    T(h)_(w,z)=product_j binomial(w_j,z_j) h_j^(w_j-z_j)
                 if z<=w, and 0 otherwise.                   (5)

Every z in (5) belongs to T. With h_i=(c L_j(u_i))_j, the binomial theorem gives

    v(x+u_i)=T(h_i)v(x), T(h)T(h')=T(h+h'),
    T(h)^(-1)=T(-h).                                         (6)

These matrices are integral over O and unit triangular in total-degree order. Their ordinary nM-by-nM rational representations are INTEGER matrices. Use the 2s signed generators T(h_i),T(-h_i). Construction and all field powers have polynomial cost in n,M,s,ell,D and original bit height beta. Binomial and power heights are polynomial in numerical D, not merely log D.

## 3. Rational orbit span using actual translates

Start with the actual point a and v(a). Maintain a Q-linearly independent list of ordinary value columns. Process each retained column under every signed generator, retaining a translated column exactly when it increases the Q-span and recording its actual point of A. At most nM-1 increases occur. Once every retained column has been processed, the resulting space W_Q is stable under the signed generators and contains v(a). Therefore

    W_Q=span_Q{v(x):x in A}.                                 (7)

Every retained point has translation path length at most nM-1: each extra step in a retained path adds a new independent column. Its integer Lambda-coordinates thus have absolute value at most nM. Actual value heights are polynomial in n,M,D,beta. This exact orbit step handles rank-deficient sources and all polynomial identities on the affine source without a probabilistic polynomial-identity test.

Let w_1,...,w_t be the retained ordinary columns, t=dim_Q W_Q. Acquire

    E=sum_j Z w_j, C=W_Q intersect Z^(nM), m=[C:E].            (8)

Rational kernels and ordinary integer normal forms compute these full rank-t lattices and the positive integer m. Maximal-minor bounds on the actual seed rows give log m polynomial in n,M,D,beta. C is stable under every signed translation because W_Q and Z^(nM) are stable. No principal ideal generator or source-module freeness is assumed.

## 4. Integral closure with actual-word witnesses

Initialize E_0=E and queue all retained actual points. For each queued point x and each signed increment ±u_i, compute the actual value v(x±u_i). Test membership in the current Z-module by ordinary normal forms. If it is outside, adjoin it, store its actual point and queue that point. Otherwise discard the offer.

Every current module lies between E and C. Each accepted offer reduces its index in C by an integer factor at least2. There are at most floor(log_2 m) such offers. Beyond the rational-span phase, at most

    2s (t+floor(log_2 m))                                    (9)

translated offers are processed. Every stored point has path length at most nM+floor(log_2 m), hence polynomial written height. Bases stored in HNF relative to C have entries bounded by the initial index m. Consequently every intermediate lattice basis and every rejected actual offer has polynomial bit length in the charged parameters. This bound is linear/polynomial in original height, not an iteration-dependent power of it.

At termination each translation of every actual generator belongs to the final module. Z-linearity makes the module translation-stable. Since it contains v(a), it contains the values at every word of a+Lambda by(6). Conversely every stored generator is an actual value. Thus the module is exactly V_Z. This is a global index argument; no prime factoring, local precision oracle or finite-ring enumeration is needed.

The constant coordinate of each actual value is1. Hence the level-one slice of V_Z is exactly the integer affine hull of all actual feature values: its integer combination coefficients sum to1. This is an affine hull, not a statement that every point of that slice is an attained value. Taking the O-span of V_Z gives V_O exactly. Alternatively the same closure can be performed using K-span and O-modules from the outset, with at most M rational-span increases.

For coefficient integrality put U=span_K V_O and Z={c in K^M:c^T u=0 for every u in U}. The full integer-valued coefficient set contains the entire K-space Z of identities on A; it is NOT a finitely generated coefficient lattice when U is proper. Return an exact K-basis of Z together with the full finite lattice

    D_U={f in U^*:f(V_O) subset O}.

Ordinary integer normal forms on the rational multiplication matrices acquire D_U. Exact K-linear elimination acquires a section s:U^*->K^M of coefficient restriction. The represented full answer is Z+s(D_U). Equivalently return the finite coefficient lattice modulo identities, with this exact section retained for lifting. Any positive coefficient metric on that quotient requires its separately justified metric transport. This required representation also applies after any requested output projection that lowers rational rank.

## 5. Cost, prior credit and the physical-cap boundary

The complete operation has deterministic bit cost

    poly(n,r,s,ell,M,D+1,beta),                              (10)

with an absolute exponent on original beta. Acquiring the affine basis/readings, if not supplied, is separately charged. All actual generating words, failed translation offers, integer normal forms, output maps and coefficient duals are included. For M and numerical D quasipolynomial in n, so is the acquisition, with fixed original-height exponent. In particular (D+1)^ell gives an explicit sufficient structural bound. Sparse requested width P alone does not control this cost; a dense norm observable can involve n active readings.

The theorem can handle a written additive hash bucket or subfield-linear affine reading fibre even when it is not an O-ideal coset. It acquires values on the WHOLE affine source. Translations generally increase physical energy; no stored generator is promised to meet a specified energy cap. Thus this does not compute capped values, an occupied bucket, an attained useful tag, or a minimum. A separately priced geometric search can use the acquired coefficient lattice and a proved original evaluation inequality. A passing relation and its original-word readout remain separate obligations. Generic filtration on rank M is not asserted to be quasipolynomial merely because the value module is acquired in that time.

Prior credit: [integer-valued polynomial image acquisition](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md) gives the physical Newton-simplex value lattice and exact dual transport, with generic count binomial(s+D,D). [Dyadic unit-order value modules](DYADIC_UNIT_ORDER_VALUE_MODULES.md) supplies finite-length value-orbit closure in the multiplicative setting. [Nonnegative multiplicative-character acquisition](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) supplies sparse whole-ideal acquisition without the downward expansion. The separate unpublished workspace manuscript `research-audits/dyadic-single-row/CAPPED_GLUE_TREES_FOR_QUARTIC_RELATION_READOUT.md` already uses this downward monomial family for ADDITIVE BILINEAR joins on a priced capped tree; it is an unbundled comparison, not a proof dependency here. The present proof isolates the uncapped integral TRANSLATION orbit, including rank-deficient affine sources and its ordinary Z-span, and replaces the physical Newton-simplex count by polynomial cost in the written translation-stable feature closure. It does not replace the capped tree or leaf-CVP prices in those priors.

The earlier [integral overflow sections](../../INTEGRAL_OVERFLOW_SECTIONS.md) and [whole-precision rational readout](../../WHOLE_PRECISION_RATIONAL_READOUT.md) use integral polynomial translations/HNF on supplied finite graphs; [expanded conductor sublines](../../EXPANDED_CONDUCTOR_SUBLINES.md) uses translation-closed K-feature graph spans. The orbit/index proof above is a self-contained global composition of these operations, not a new closure algorithm.

There is also a direct inherited finite-graph proof of the same interface. Integer Newton interpolation in each SOURCE coordinate shows that all values on A are Z-generated by the rectangular grid a+sum_i j_i u_i with 0<=j_i<=D. Its exponential point count is not enumerated: use s one-state layers, each with D+1 translation edges, and compute E_j=sum_(t=0)^D T(t h_j) E_(j-1), starting with E_0=Z v(a). The integer HNF graph transfer on the written M features gives the same V_Z in polynomial(n,M,s,D,beta) work. All actual grid values have polynomial height. If actual generators are wanted in this alternative too, retain rationally independent actual candidate rows at each layer, then accept only index-enlarging remaining rows; the bounded-entry maximal-minor estimate bounds their number polynomially. Every retained source coefficient then lies between0 and D. Thus the unrestricted affine source has an explicitly acquired graph for WHOLE-value acquisition; no physical energy restriction is imposed on its paths.

Review record: all four full working-copy and full final source-copy analytical reviews through (10), Sections 1–5: PASS (author/socratic peer, root, proof auditor, results auditor), including the rank-deficient coefficient-dual representation and finite-grid/Newton alternative. Promotion changed only portable references, provenance and review metadata; final freeze changed only this factual review record and the header. The reviewed mathematical body is preserved.
