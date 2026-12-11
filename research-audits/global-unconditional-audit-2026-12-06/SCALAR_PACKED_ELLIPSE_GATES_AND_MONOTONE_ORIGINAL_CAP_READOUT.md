# Scalar-packed ellipse gates and monotone original-cap readout

Alexander Kolpakov — Advent 2026

Analytical proof corollary, 11 December 2026.

The Chebyshev ellipse metric and its monotone grade search also apply to an arbitrary ordinary rational lattice, or to a fixed-rank marked lattice, after an injective scalar packing. The packed source need not be an ideal. One uses the actual acquired coefficient-module determinant instead of the unary ideal/index formula. This is a measured cap reader with a complete finite algorithm; it does not supply a passing first-bearing cap on every input.

## 1. Keep physical dimension and coefficient-field degree separate

Let L=B Z^d subset Q^d be a full ordinary lattice of dimension d>=2, with original positive rational quadratic form q(x)=x^t Gx. Choose a dyadic field K'=Q(eta), eta=zeta_(2N), with d<=N<2d, and put R'=Z[eta]. The explicit map

    Y(x)=sum_(i=1)^d eta^(i-1) x_i                      (1)

is injective over Q. More generally one may supply any written injective rational map Y:Q^d -> K', charging its coefficients and its rational inverse on the image. Put V=Y(L) and W=Y(Q^d). Do not replace V by its R'-span or ideal saturation.

For a fixed-native-rank-r source over K=Q(zeta_(2n)), an exact K-linear chart in K^r gives the alternative packing

    N=Mn,  eta^M=zeta_(2n),
    Y(x_0,...,x_(r-1))=sum_(j=0)^(r-1) eta^j x_j,       (2)

where M is the least power of two >=r. The powers eta^(j+Mi), j<r, i<n, are distinct, so the inverse is literal rational coefficient extraction. Here d=rn and d<=N<2d. Acquiring a compact chart is optional paid preprocessing; an exact chart from the written marked action is obtained by ordinary rational elimination. In either case the decoder retains the original q, not the coefficient norm of Y.

The scalar powers 1,Y,...,Y^T are formally independent over K'. Indeed restriction to a rational line x=t v with Y(v)!=0 makes any formal relation a univariate polynomial in t with distinct powers and nonzero scalar multipliers.

## 2. The actual full integral coefficient module

For a fixed integer T>=1, let u=T+1 and acquire

    Lambda_T={a in (K')^u:
                 sum_(j=0)^T a_j Y(x)^j in R'
                                      for every x in L}. (3)

This is an R'-module because multiplication of a coefficient vector by an element of R' preserves all integral output values. No R'-action on the source is needed. It is full and discrete: if D clears the denominators of an ordinary basis of V then direct_sum_j D^j R' is contained in Lambda_T; evaluation at 0,v,2v,...,Tv for any nonzero v in V bounds it above by the inverse image of (R')^u under an invertible Vandermonde matrix.

The exact acquisition uses the actual source basis b_1,...,b_d. A degree-at-most-T polynomial P(sum_i Y(b_i) z_i) is integer-valued on Z^d if and only if its values at beta>=0, |beta|<=T, lie in R'. This follows from multivariate Newton differences and integer-valued binomial polynomials, including at negative integers. Form that simplex evaluation matrix, choose an invertible u-row block, clear its rational field denominators and acquire the remaining congruence kernel by ordinary integer HNF. The result is an actual ordinary basis of Lambda_T with integral eta action and polynomial lifts.

The complete cost is (d+N+T+1)^(O(T+1)) times a fixed polynomial in original bits. The stronger native-variable q-ordering algorithm from the unary ideal case is not invoked: V need not be R'-stable. Its raw ideal/index formula is likewise not asserted here.

## 3. One compatible ellipse metric and its exact measured gate

Fix a positive-sided rational box B_0 in physical R^d and write C_U=B_0 intersect {q<=U}. The exact minimizer p of q on B_0 is independent of U. Empty and tangent bodies are treated directly, as in the parent grade-search proof.

At every complex embedding sigma of K', acquire a certified enclosure

    sigma(Y(C_U)) subset sigma(Y(p))+sigma(e)b_0(U)E_rho,
    e=1 or i,  rho>1 rational,  b_0(U)>0 rational.        (4)

The deterministic acquisition uses the real and imaginary supports of sigma((Y(x)-Y(p))/e) on the d-dimensional original body. Their algebraic coefficients have polynomial bit height in the written packing. Fix rational approximants, support grids and radius grids before U. Exact rational convex QP on a box with one rational halfspace and integer bisection produce the same safe monotone bounds as in the parent addendum. The support count is O(N), not O(d) when these parameters differ. All numerical queries still have physical dimension d.

Define the Chebyshev basis in the scalar variable X by

    P_j(X)=T_j((X-Y(p))/(2e b_0(U))),
    d_j=(rho^j+rho^(-j))/2.

Give its coefficient vector the diagonal metric sum_j d_j^2 |a_j|^2 and transport to the monomials. This is one exactly written positive K'-Hermitian form H_e(U). The elementary Chebyshev boundary identity and maximum modulus give

    |sigma(P(Y(x)))|^2 <= u ||sigma(P)||_(H_e(U))^2
                     for every x in C_U.               (5)

The point factor is u, independent of d and N.

Let G_e(U) be its actual rational trace Gram in the acquired ordinary basis of Lambda_T, using Tr_(K'/Q)/N. The triangular leading coefficients yield

    det G_e(U)=K_e b_0(U)^(N T(T+1)),                  (6)

where K_e>0 is an exactly computed rational independent of U. Compute it once by taking b_0=1. Translation by Y(p) does not change the determinant of the coefficient-basis transformation. Formula (6) is valid for every full coefficient module, so it does not require ideal structure in V.

The exact sufficient predicate is

    u^(Nu) det G_e(U)<1.                                (7)

It forces a nonzero canonical prefix of squared slopes below 1/u on the native-rank-u coefficient module over K'. Its scalar eta action is integral and isometric; equivalently use the established real-field adapter of native rank 2u. Evaluation at any original x in L intersect C_U is an R'-linear map from Lambda_T into R', by (3). Successive semistable quotient contraction and (5) force the entire selected prefix to vanish at every such x. Source R'-invariance is never used.

## 4. Complete original inverse and unknown-grade search

A nonzero polynomial in that prefix has at most T distinct roots in K'. Factor it by the standard classical number-field algorithm and keep all linear roots. A nonzero constant gives no candidates. For each root z, solve Y(x)=z in the exact rational image W; reject z outside W, and otherwise recover its unique rational inverse x. Test x in L, discard zero for SVP, and check the original energy, exact chamber and all original filters. All retained costs are evaluated in q. No root-hit probability is introduced.

Every nonzero original word of the passing body satisfying those filters is returned. In particular a passing scalar bank can protect at most T distinct source words, counting zero if present. No finite physical value lattice is assumed.

Choose a positive integer D_q clearing the original ordinary Gram B^t G B, and choose any genuine nonzero incumbent of norm M; an original basis word suffices. Then q(L) subset (1/D_q)Z and K_max=D_q M is an integer with polynomial binary length. With the fixed approximants and grids in (4), the scalar radius b_0(U) is nondecreasing. Hence (6)--(7) give a monotone passing predicate. Declare empty and tangent bodies passing, treating tangent p by exact source tests. For each orientation binary-search the largest passing k in 0<=k<=K_max at energy U=k/D_q.

There are O(log(K_max+1)) deterministic predicate calls and at most one final canonical-prefix call per orientation. If the conservative predicate passes at an original first's unknown grade in one first-bearing box/chamber, its final cap contains that first, so the complete field-root inverse returns it. No numerical grade scan or supplied minimum is needed. Comparing all genuine candidates from a paid bank returns the original minimum under exactly that coverage premise. It does not prove the premise, nor retain all original ties unless all of them occur in passing caps.

## 5. Costs and exact scope

Let beta include the source, packing and its inverse, original G, box, incumbent and every written tolerance/parameter. The total classical cost is

    (d+N+T+1)^(O(T+1)) poly(beta),                       (8)

with a fixed exponent on original binary height. This includes all support QPs, every empty halfspace case, exact module acquisition, grade bisections, determinant powers and root inversions. There is no numerical inverse-cap-width or numerical-grade factor. The coefficient-filtration calls retain their separate clock

    exp(O((T+1)^4 log^2(2N)+(T+1)^8))
                         poly(acquired height, confidence bits). (9)

All recognized failure budgets are allocated over the whole bounded portfolio and any preceding randomized chart construction. The geometric enclosure and monotone grade search themselves are deterministic. Every false branch is included in (8)--(9).

At fixed T and N<2d this is strict quasipolynomial in ordinary dimension d, with a fixed polynomial original-height exponent. At fixed original native rank r and N=O_r(n), it is strict quasipolynomial in the original cyclotomic degree n. The larger coefficient field and its genuine native rank T+1 are both charged. Growing T retains the generic rank dependence in (9).

Thus arbitrary ordinary or fixed-rank inputs have an actual acquired coefficient module, a source-built ellipse metric, a measured determinant test, and a complete original-word reader with a polynomial-bit energy search. No universal passing test is established. Singleton first-shell occupancy alone still does not imply that the full cap satisfies (7). The local-orientation/geometric-mean refinement discussed separately is not used here.

## 6. Operative proofs

The injective packing, full additive-source coefficient module and exact original inverse are proved in [scalar packing and original-cap Grams](SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md), reviewed source-draft SHA256 12bb0f687d798fde6dc7fbdfe5d1594aa282ce8a1325dcfd4fbca575bbc0a0be; their short arguments are reproduced above. The actual Chebyshev metric and prefix reader are in the [Chebyshev ellipse proof](CHEBYSHEV_ELLIPSE_METRICS_ON_SOURCE_ACQUIRED_CAPS.md), reviewed source-draft SHA256 2be0495055c44f6a8dcba60a3fdca8ba05bd9d5110f42fd1885f373bdfb905d7. The full fixed-grid energy search is in the [monotone energy-search proof](MONOTONE_ENERGY_SEARCH_FOR_CERTIFIED_ELLIPSE_CAPS.md), reviewed source-draft SHA256 5259c46a21e4ba7958c30df0a8ae1a2d05b462eb5fe94bdbfbca4caa72a27e6e. The parent proposed this direct composition and the determinant-only substitution for the unavailable ideal formula.

All work was analytical. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
