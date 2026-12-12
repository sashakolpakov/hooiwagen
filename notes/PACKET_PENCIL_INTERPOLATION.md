# Selecting a pencil guide for an arbitrary valuation projection

Let K be the power-of-two cyclotomic field of degree n, and I a fractional ideal with squared norm q(z) = Tr(αz z̄)/n. Put g_I = (det G_I)^(1/n), and write A_z = (z)/I. Two nonzero input words a,b with q(a),q(b) ≤ G g_I define the pencil xa+yb for coprime rational integers x,y. Assume r=a/b is nonreal and G≥1. A hidden target f satisfies q(f)≤n g_I, as holds for every shortest word by Minkowski's theorem.

For a Galois subgroup H and an automorphism τ set P=(1−τ)Avg_H/2. A slope qualifies if P v(A_{xa+yb}) = P v(A_f), where v is the prime-ideal exponent array. Equip it with the norm ∑|v_Q| log NQ. The following list requires only the input words and their energy cap.

* If τH meets the stabilizer of r, return b. Every nonzero word in the pencil gives the same projection, since (xa+yb)/b is fixed by an element of τH and the Galois group is abelian.
* Otherwise list the primitive slopes with X₀=max(|x|,|y|) ≤ (4n⌈G⌉)^100, and the rational projective roots of **one nonzero integer binary form** of degree ⌊[Q(r):Q]/8⌋. This list contains every qualifying slope. The same form works simultaneously for every nontrivial projection of this kind.

The number of candidates and the cost are polynomial in n,G and the input bit length, with bounded-error quantum integer factoring. In particular the exponent is independent of |H|. Computing the ideals of these actual words can expose a prime absent from both source ideals. Existence of input pencils covering a minimum's required projections is a separate hypothesis. [Tower guide theorem](PENCIL_GUIDE_ACQUISITION.md)

## The norm form and its discriminant

Put E=Q(r), d=[E:Q], J=(r,1)O_E and U=(a,b)/I. Up to sign the homogeneous form F(X,Y)=N_E(rX+Y)/(NJ) is the primitive integral minimal polynomial of −1/r in homogeneous coordinates. Indeed at each prime the minimum coefficient valuation of a product is the sum of the minima for its factors by Gauss's lemma. Thus the coefficient content of the numerator is NJ. All d roots are distinct. For W=(xr+y)/J we have |F(x,y)|=NW and A_{xa+yb}=U(W O_K).

At every embedding the identities eliminating y or x give |x||r−r̄|≤2|xr+y| and |y||r−r̄|≤2|r||xr+y|. The ideal (r−r̄)/(J J̄) is nonzero and integral. Also ((r)/J)O_K=A_a/U and ((1)/J)O_K=A_b/U. Weighted AM–GM gives (NA_z)^(1/n)≤√(q(z)/g_I). Multiplication over embeddings and division by (NJ)² thus give

    X₀ ≤ 2√G (NW)^(1/d).                                             (1)

The Mahler measure M(F)=∏ᵢmax(1,|rᵢ|)/(NJ) has (n/d)-th power ∏ᵢmax(|aᵢ|,|bᵢ|)/N((a,b)), this time using the embeddings of K. By weighted AM–GM applied to max(|aᵢ|,|bᵢ|)²≤|aᵢ|²+|bᵢ|² and by (a,b)⊆I, we get M(F)≤(2G)^(d/2). The product of all squared pair determinants of the linear factors bounds the discriminant by

    1 ≤ |disc F| ≤ 2^[d(d−1)] M(F)^[2(d−1)] ≤ (4G)^[d(d−1)].        (2)

## Finding all shared rational residue classes

For each rational prime ℓ embed E in an algebraic closure of Q_ℓ in all d ways and normalize v_ℓ(ℓ)=1. Normalize each projective root of F locally by making its minimum coordinate valuation zero. At depth h≥1 retain every rational projective residue class modulo ℓ^h whose determinant with at least two distinct normalized roots has valuation ≥h. Write m_v for the number of roots matching the class v. Two matching roots have normalized determinant of valuation ≥h and can share at most one rational class at each depth. By primitivity, the local discriminant valuation equals twice the sum of the valuations of these pair determinants. Using m²≤4 binom(m,2) when m≥2 gives

    V = ∑_{ℓ,v} m_v² log ℓ ≤ 2 log |disc F|.                           (3)

Factor disc F. In the chart [z:1], for z=c+ℓ^h Z substitute into F(z,1) and divide by the greatest common power of ℓ in the coefficients. The degree of the reduction modulo ℓ equals the number of roots in this closed disc. Each locally normalized linear factor reduces to a constant outside the disc and has unit leading coefficient inside it. Possible next digits are among the roots of the reduction in the residue field. Compute these by finite-field polynomial factoring, test each child by substituting again, and recurse only when its count is at least two. At the first level also test [1:0] in the reversed chart F(1,z), starting at z=0 modulo ℓ. Its descendants use this chart. Recomputing degrees after substitution accounts for fractional contacts at ramified primes. Equations (2) and (3) bound the number of retained classes and h log ℓ at each one. At most d children per finite-chart node need testing, with one extra infinity test at the root. No enumeration of a large residue field is needed.

## Divisibility on a qualifying slope

Fix a primitive pair (x,y). At ℓ put vᵢ = v_ℓ(xrᵢ+y) − min(v_ℓ(rᵢ),0). These nonnegative numbers are the local valuations of W. Their total weighted sum over primes and embeddings is log NW. Let C_ℓ be the sum of m_v on the path of [x:y] in the retained tree for ℓ. Put C=∑ C_ℓ log ℓ.

The image of H on E and its translate by τ are disjoint in the second clause of the theorem. Consequently ‖P eᵢ‖₁=1 and ‖P‖₁→₁≤1. At an odd prime all vᵢ are integers since E is unramified there. The nested sets {i : vᵢ≥h} of size at least two contribute a nonnegative vector w of mass C_ℓ. All remaining positive layers are singletons on one common index. Writing v=w+s eᵢ and using the two norm bounds yields

    ‖v‖₁ ≤ ‖Pv‖₁ + 2C_ℓ.

At 2 there is a unique prime of E. All vᵢ agree, Pv=0, and C₂=d⌊vᵢ⌋, leaving a fractional remainder of total size less than d. The embeddings of E each repeat n/d times upstairs. For a qualifying slope, the projected exponent array of W O_K equals Pv(A_f)−Pv(U). Since U divides A_a and both U,A_f are integral,

    ∑_ℓ ‖Pv(ℓ)‖₁ log ℓ ≤ (d/n)(log NA_f + log NU) ≤ (d/2)log(nG).

In this equality of weights, an exponent u at a prime ideal of ramification index e and residue degree s occurs es times with local value u/e. Combining the inequalities with (1) gives

    C ≥ (d/2)log X₀ − (d/2)log(2√G) − (d/4)log(nG) − (d/2)log 2.    (4)

## Interpolation for every height

Set k=⌊d/8⌋. Construct a full-rank sublattice of the k+1 coefficients of homogeneous integer forms Q of degree k. At each retained node of depth h, with cumulative weight w equal to the sum of m_v along the path through that node, impose

    Q(c+ℓ^h Z,1) ∈ ℓ^w Z_ℓ[Z].

Use Q(1,c+ℓ^h Z) in the infinity chart. These are integer linear congruences on coefficients, so integral lattice arithmetic computes a basis. For the index bound, after imposing the parent constraint divide its substituted polynomial by the parent common power of ℓ. This gives a polynomial with integral local coefficients. At a child of new weight m and digit j, translate by j and substitute ℓZ. The coefficient of Z^i now requires at most m−i further powers of ℓ for i<m. The extra index is at most ℓ^[m(m+1)/2] even for m>k. Constraints from other nodes can only decrease the additional index. The log index of the final lattice is therefore at most V.

LLL gives a nonzero form Q with

    log ‖Q‖₂ ≤ (k/2)log 2 + V/(k+1) ≤ (k/2)log 2 + 16d log(4G).

For a primitive slope its chart denominator is an ℓ-adic unit. Thus Q(x,y) is an integer divisible by the product of the terminal powers on all the paths it reaches, of log size C. Its absolute value is at most √(k+1) ‖Q‖₂ X₀^k. By (4), when X₀>(4n⌈G⌉)^100 the log divisor is strictly larger than the logarithm of this upper bound. Indeed d/2−k≥3d/8 and all the additive log terms combined are at most 20d log(4n⌈G⌉). Hence Q(x,y)=0. For k=0 this excludes all slopes above the threshold.

Computing F, factoring its discriminant, finding the residue-field roots, forming the congruence lattice, reducing its basis, and factoring Q over the rationals all take polynomial bit time with the stated quantum integer factoring and ordinary randomized finite-field factoring. Each substitution and congruence has polynomial bit length by (2) and (3). Use a rational upper bound for G and amplify the factoring calls for the chosen overall error probability. The small-slope scan takes O((4n⌈G⌉)^200) pairs. The actual interpolation vector and row energies give a smaller certified cutoff when available. This pays for acquisition from every polynomial-energy input pencil in the stated class for every subgroup size. [Quantum integer factoring](https://arxiv.org/abs/quant-ph/9508027)

## Several pencils contributing to the same projection

Let there be m pairs of input words (a_j,b_j) with the same energy cap G. Use a common parameter [x:y] but form a different word g_j=xa_j+yb_j in each pair. Suppose the nonreal ratios a_j/b_j have pairwise disjoint conjugacy orbits and P is active on each orbit (the second case of the theorem). Suppose merely that

    Pv(A_f) = ∑ λ_j Pv(A_{g_j}),                ∑ λ_j = 1.            (5)

The coefficients may be arbitrary signed real numbers. The algorithm uses none of them. One list contains every possible common parameter, with at most (4n⌈G⌉)^{O(m²)} small-slope trials and at most ⌊n/8⌋ additional rational roots. This is quasipolynomial for polylogarithmic m and polynomial G. No individual guide has to supply the whole projection.

Use a distinct type for each primitive norm form F_j. Give each of its d_j conjugate roots the weight s_i=n/d_j. At each ℓ let c_ij be the valuation of the determinant of two distinct locally normalized roots (indices i,j now range over roots). Allow root i's rational path to continue to depth

    h_i = max_{j≠i, s_j≥s_i} ceil[(s_j/s_i) floor(c_ij)],

with an empty maximum equal to zero. Give each node weight equal to the sum of s_i over its allowed roots. Let C_ℓ be the sum of node weights on a given rational path. A singleton can now contribute for several digits after its last common prefix with a root of larger weight.

Writing T=∑_{i<j,ℓ} s_i s_j c_ij log ℓ, the sum V' of squared node weights times log ℓ is at most 6T. The off-diagonal terms contribute at most 2T, since two rational paths overlap to depth at most c_ij. For diagonal terms charge s_i² h_i to all eligible partners. Positive floors are at least one and ceil[(s_j/s_i)floor(c_ij)] ≤ 2(s_j/s_i)c_ij. This adds at most 4T. Within a type the unweighted pair sum is half its log discriminant. Between types it is the log of the absolute resultant. The pair determinant bound in (2) gives log |Res(F_j,F_l)|≤d_j d_l log(4G). Hence

    V' ≤ 3(mn)² log(4G).                                               (6)

To compute the paths using only rational polynomials, factor the discriminant of the squarefree product of the F_j. When several roots meet in a rational disc of depth h, continue each type i to depth ceil(h s_j/s_i) for each other root j there of at least its weight. Inherit deadlines along descendants containing that type. The closed-disc degrees in the preceding algorithm give the number of roots of every type. Keep traversing while at least two roots share a disc or a live deadline extends deeper. All these deadlines are bounded by h_i. The gain proof below uses only shared rational discs, so this shorter construction suffices.

For a primitive parameter let v_i be its contact valuation with root i. Put u_i=s_i floor(v_i). At any positive integer height t with two or more indices satisfying u_i≥t, select one such j of greatest base weight s_j. For every other active i the two roots have a common rational prefix of depth at least ceil(t/s_j). The allowed continuation therefore reaches at least ceil(t/s_i) on the path of i. Counting heights gives

    C_ℓ ≥ ∑ u_i − max_i u_i.                                          (7)

The right side is monotone in every coordinate, since it is the least sum obtained by deleting one coordinate. Put t_j=λ_j/∑|λ_j|. For root i of type j, multiply u_i by |t_j|. Bound (7) still controls the sum of all these new masses except the largest. Before flooring, each root's signed contribution is the projection of its indicator repeated on its n/d_j embeddings upstairs, multiplied by t_j v_i. Its ℓ¹ norm is exactly |t_j|s_i v_i by the active-projection assumption. By the triangle inequality the total mass is at most the norm of the signed sum plus twice the mass outside its largest term. At odd primes all valuations are integral. At 2 flooring loses total normalized mass less than n, and both the floored and original vectors from each type are constant and have zero projection. With C=∑ C_ℓ log ℓ we obtain

    2C ≥ n log(X₀/(2√G)) − (n/2)log(nG) − n log 2.                   (8)

Indeed the total unrounded mass is ∑ |t_j|(n/d_j)log NW_j, so (1) bounds it from below. By (5) the projected sum for the W_j has norm at most (log NA_f)/(∑|λ_j|)+∑|t_j| log NU_j. This is at most (n/2)log(nG) since ∑|λ_j|≥1.

Use the same interpolation lattice with the new node weights and degree k=⌊n/8⌋. By (6), log ‖Q‖₂ ≤ (k/2)log 2 + 24m²n log(4G). Comparing its evaluation bound with (8) shows that X₀>(4n⌈G⌉)^{100m²} forces Q(x,y)=0. Factor it once. For each returned parameter the arrays of the m actual words are explicit. The true projected array belongs to their affine span. On the dyadic tower projections their denominators divide n. The norm bound NA_f≤n^(n/2) gives polynomially bounded coordinates of nPv(A_f). Choose linearly independent pivot coordinates for the direction space and enumerate their bounded integer values. Each tuple fixes at most one array in the affine span. This costs n^{O(m)} times polynomial arithmetic for that span. Repeating this for O(log n) levels still has quasipolynomial cost under the stated bounds. Recovering a shortest generator from the resulting ideal retains its own unit-search cost.

For a known projective linear relation between two slopes, substitute it into one pencil and clear rational scalar content. The theorem uses the normalized lengths of the resulting rows. It gives no bound for two independently chosen parameters. The joint construction arose from the parallel conductor-descent discussion.

## Exact replays

The full single-form selector checks 968 primitive pairs against independent valuations, including fractional contact at the ramified prime and a residue class at infinity. For the degree-eight cyclotomic pencil a=1, b=1+2ζ it obtains Q=128(X+Y) and an absolute slope-height cutoff of 226. The code uses classical FLINT factoring. [Full discriminant selector](../code/experiments/packet_form_selector.py)

A separate degree-eight CRT fixture recovers the slope (5,3) from shared residues of its two input words. It derives five split prime powers by an integer Smith form. The certified divisor exceeds the upper bound on polynomial evaluations at every qualifying height-at-most-ten slope before the interpolant is factored. This fixture uses a quadratic interpolant with singleton conditions on its selected primes. It tests the divisibility and recovery operation on an engineered input. [Bounded-height replay](../code/experiments/packet_pencil_replay.py)

For the shared-parameter selector, 1,536 primitive-pair checks compare both charts to direct root-by-root divisibility. In the unequal-weight fixture a singleton continues to depth 16 after separating from its companion at depth 2. The program checks the determinant budget, every congruence and the returned interpolation form. [Joint weighted selector](../code/experiments/joint_packet_selector.py)

## Repairing small errors in the recovered projections

Consider the dyadic tower of the cyclic group generated by ζ↦ζ⁵, with H of index two in ⟨H,τ⟩ at each band. Allow the selected arrays to differ from the true arrays by projections of integral divisors. Let T bound the sum of the norms of these residual projections over all bands. For an individual physical pencil, an error of norm T_j adds at most (d/n)T_j to the bound on the projected norm above (4). For a shared-parameter affine combination the addition before (8) is at most T_j. Thus increasing the small-height cap by exp(O(T_j/n)) suffices.

Each nonzero residual on a pair of H-orbits of primes of size h has entries k/(2h) on one and −k/(2h) on the other, for an integer k. It is a sum of |k| signed atoms P e_Q, with aggregate cost |k| log NQ. The dyadic prime projects to zero. Enumerate signed atoms across all bands by increasing cost, allowing repetitions, up to total cost T. This also acquires rational primes absent from the input list. The number of multisets is O(exp(2T)). Indeed every odd prime ideal has NQ≡1 modulo 2n, since reduction preserves the order of ζ there. There are at most n ideals for any given norm. Consequently the sum of (NQ)^(−2) over signed atoms and bands is O(log(n+2)/n). The product of (1−(NQ)^(−2))^(−1) over their types is bounded by an absolute constant, giving the count by exponential weighting. Construct the catalogue by sieving rational primes through exp(T), decomposing them in K, and listing the atoms of permitted norm. Sorted multiset enumeration takes exp(O(T)) times polynomial arithmetic, including unsuccessful prefixes.

For rational affine coefficients in (5), an approximate predicted array must be selected on the correct band grid with integral orbit-sum differences for this enumeration to apply. An actual physical guide supplies these integrality conditions automatically. For a predicted integral-grid array, its coordinates are bounded by those of the target plus T/log 2, so the same pivot enumeration applies. Correct the candidate arrays, reconstruct their possible cofactors and retain the original unit-search and verification steps. The correction cost is quasipolynomial when T is polylogarithmic in the input. Large isolated primes can exceed that budget.

## A basis whose two-row guides all miss a minimum

In degree 32 take p=133121, ω=59108 and I=ker(ev_ω). Independent enumeration finds no words of squared energy one through four and exactly 64 at energy five, the signed rotations of f=1−X+X²−X⁴+X¹⁵. Its absolute norm is p·31². At ℓ=31 its ideal contains the unique prime determined by X²+7X+30, with exponent one. Substitution of −X gives a distinct prime, so the last conductor projection of this ideal is nonzero at 31.

Start with h₀=p. Let h_j=X^j+c_j for 1≤j<32, taking c_j divisible by ℓ³ and congruent to −ω^j modulo p, with the centered choice modulo pℓ³. Use b₀=h₀, b_j=h_j+ℓj h_{j+1} for 1≤j≤30, and b₃₁=h₃₁−ℓ²h₀. This change of basis has determinant one by expansion along its first row. The measured maximum squared length is below 32^17. Modulo ℓ³ the rows are u_j X^j(1+ℓ t_j X), with u₀=p, the other u_j=1, and t₀=0, t_j=j for 1≤j≤30, t₃₁=ℓp. Their tags are distinct modulo ℓ².

At every place above 31 the residue of X has order 64 and has order 32 modulo the scalar group of order 30. Two leading monomials in distinct positions modulo 32 therefore give independent residues over the prime field. A primitive rational-integer combination of such rotated rows has valuation zero at every place over 31. If their leading positions coincide, remove the common monomial and absorb signs and u_j into integer coefficients A,B. When A+B is a unit the same conclusion holds. Otherwise A,B are units. For distinct rows the valuation at every place is

    min(v_ℓ(A+B), 1+v_ℓ(t_i−t_j)) ≤ 2.

Indeed the coefficient of X is ℓ[A(t_i−t_j)+(A+B)t_j], and 1,X remain independent over the prime field at every place. This calculation is exact from the residue modulo ℓ³. Aligned rotations of the same row give a scalar multiple or zero. Rational rescaling adds equal valuations at all these places.

Thus every nonzero combination of two signed rotated basis rows, and every affine combination of their projected arrays, misses the required nonzero entry at 31. This example concerns the displayed basis. It leaves open adaptive choices of bases, higher-dimensional families and the small-error repair above. [Basis and exhaustive minimum check](../code/experiments/rotated_pencil_coverage.py)

This particular miss has a positive repair that bypasses principal-generator recovery. For threshold B=5 the replay generates every odd prime ideal Q above ℓ≤n, ℓ≠p, with NQ≤n² and B≤(8/5)(p NQ)^(2/n). Exactly 16 ideals qualify, including the oriented prime in the minimum. The selection uses n,p,B alone. For each candidate, g(IQ)=(p NQ)^(2/n) in the physical coefficient metric, so the rank-one binary-form theorem prices all 16 sublattices in quasipolynomial time. The correct one contains f. The replay verifies the determinant gates and the original minimum by exhaustive arithmetic; the complexity of the alternative sublattice calls follows from the theorem. The guarantee requires some qualifying ideal to divide the minimum's cofactor. [Binary-form descent](BINARY_FORM_DESCENT.md)
