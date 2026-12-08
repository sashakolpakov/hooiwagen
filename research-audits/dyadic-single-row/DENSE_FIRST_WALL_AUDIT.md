# Audit of dense competitors at the first metric wall

Alexander Kolpakov

The [first-wall proof](DENSE_FIRST_WALL_FRACTIONS.md) passes independent mathematical audit. It starts with the known coefficient cube and constructs a rational invariant endpoint. Every new minimizer at the first tie has large sparse-fraction complexity. The construction computes the segment, not the wall or an entering word. No numerical experiment was repeated.

## Count, probability and precision

For fixed numerator and denominator supports, determinant and adjugate coordinate tests have degree at most n in at most 2s real parameters. Half-integer thresholds have strict signs at each integral represented word. Warren's bound therefore counts all integral represented words in the polynomial coordinate box by n^O(s), without a coefficient-height bound. Allowing real parameter values only enlarges the set. The strict-sign theorem is also stated as Proposition 5.4 in [Alon's survey](https://web.math.princeton.edu/~nalon/PDFS/tools1.pdf#page=17).

For a nonroot integral word, h(h-1) is a nonzero real algebraic integer. Its norm makes the product of x_i times absolute x_i-1 at least one. The scalar inequality remains valid after clipping at K=2+log H: above K the expression is at most exp(-2), while below K its larger stationary value is less than 0.86. This gives a fixed gap above one for the clipped mean. Independent fair indicators followed by conditioning on exactly half the places give lower-tail failure exp(-Omega(n/log n)); conditioning costs only O(sqrt n). This dominates the n^O(s) union bound for s<c n/log²n.

Rational rounding changes operator norm by at most 3n^-9 and energy through coefficient cap 2n^4 by at most 6n^-5. The endpoint remains at least n^-4 times the coefficient metric and keeps excluded sparse words above one. Half its eigenvalues are at most 3n^-4, all are at most three, and Minkowski gives an endpoint minimum below one. Every possible contact has coefficient energy at most n^4. Only finitely many words matter, an interior first contact exists, and its rational parameter has O(log n) bits. This bit bound does not find the parameter.

The nonzero first lag proves ordinary indecomposability at the wall. All coordinate basis vectors are shortest. In an orthogonal lattice decomposition each would belong wholly to one summand; consecutive nonzero pairings force them into the same summand. The initial cube itself is decomposable.

## Output and coverage

At the wall, the old roots remain valid shortest outputs. The obstruction is acquisition of a new contact or a subsequent improvement, not returning some shortest vector at the exact tie. Every entering word beats the old roots thereafter but need not remain a minimizer. Every minimizer strictly after the wall, including at the endpoint, is nonsparse: each excluded sparse nonroot stays above one throughout, while an entering word is below one.

The random construction succeeds with the stated high probability. It does not certify the property on each sampled input or compute its first wall. No worst-case lower bound against arbitrary Gram-dependent algorithms is claimed.

## Sparse products with a bounded total number of slots

The same count covers products of rational sparse factors and inverse factors. Let S be the total coefficient slots across all factors. For S<=n, factor divisions, numerator/denominator assignments and sites have n^O(S) patterns: ordered slot partitions contribute at most S^O(S).

Fix a pattern and use at most S real coefficient parameters. The product numerator F and denominator G have parameter degrees at most S. Their multiplication norm D(G) and adjugate coordinate comparisons have degree at most nS. There are O(n³) half-integer comparisons. Warren's bound in at most S variables is still n^O(S). The norm is positive for every actual nonzero rational denominator. Thus all integral product values in the box are counted, even if intermediate values are nonintegral or have arbitrarily large energies.

The original tail estimate therefore excludes every entering word with total S<c' n/log²n, reducing the constant if necessary. A polylogarithmic number of polylogarithmically supported factors cannot repair this family. This is stronger than the explicit binomial control, whose winner has a logarithmic trinomial product. Polynomially many factors with larger total slot count are not excluded, so this is not a lower bound against every quasipolynomial-time move sequence. Dense pivots obtained directly from the Gram also lie outside the restricted class. This extension was independently checked.

## Wall position and normalized minimum

Let s0=c n/log²n and let w enter at t*. Integrality gives

    q0(w) >= support(w) >= s(w) > s0.

Positivity of the endpoint and q_t*(w)=1 imply 1-t*<1/s0. Half the wall eigenvalues are at most 1/s0+3n^-4 and the others are at most three. For squared determinant scale g=(det G_wall)^(1/n),

    g <= sqrt(3(1/s0+3n^-4)),    mu/g = Omega(sqrt(n)/log n).

Thus the wall lies within O(log²n/n) of the endpoint and has growing normalized minimum, while its coordinate basis remains a supplied shortest basis. This independently checked corollary does not make the known shortest-vector output hard. The missing computation remains acquisition of a new minimizing direction with its full cost charged.

## Comparator distortion cannot be removed by rebasing

For any full-rank integral row bases A_B packed with masses p_B and lower form bounded by G, determinant-root superadditivity gives
\[
 g_G\ge\det\!\left(\sum_Bp_B A_B^{\mathsf T}A_B\right)^{1/D}
 \ge\sum_Bp_B|\det A_B|^{2/D}\ge\sum_Bp_B=\nu.
\]
For a signed diagonally dominant form A, the checked packing estimate therefore implies \(\mu(A)\le4g_A\). Any comparator \(G\preceq A\preceq\kappa G\) satisfies
\[
 \mu(G)\le\mu(A)\le4g_A\le4\kappa g_G,
 \qquad \kappa\ge\mu(G)/(4g_G).
\]
No self-duality is used. Minimum and determinant are invariant under unimodular rebasing, so the inequality applies in every integral chart, including those selected adaptively from the full Gram.

On this first-wall family, every such comparator consequently has \(\kappa=\Omega(\sqrt n/\log n)\). The [signed-row wall algorithm](PRICED_FIRST_SHELL_WALL.md) cannot obtain a polylogarithmic distortion guarantee by rebasing these inputs. This is a lower bound on its certified parameter, not on actual runtime or on arbitrary algorithms. Both determinant inequalities and this consequence were independently checked.

## A priced dense quantum move at the endpoint

There is an actual operation outside the sparse representation class. The existing Theorem B(b), applied to the unary marked endpoint, returns n linearly independent integral vectors with squared energies at most Phi_n² g1, where Phi_n=(sqrt(n)+7)²/(2 pi). Unary semistability makes every successive normalized determinant equal to sqrt(g1). Since g1<=3/n²,

    Phi_n² g1 <= 3(1+7/sqrt(n))^4/(4 pi²) < 1  for n>=128.

For example, sqrt(n)>11 and pi>3 bound the displayed expression by (18/11)^4/12<1. Thus a successful call gives an entire independent frame strictly improving on the old roots. On every good mask in the primary theorem, each returned word has the proved large sparse-fraction complexity. The algorithm does not enumerate those fractions. Its guarantee is zero error with recognized failure, so repetition has expected quasipolynomial cost. This uses the existing theorem; no quantum program was executed in this audit. [Pinned theorem, MeetsTheoremBb and Theorem_Bb](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L370)

Independence does not certify a lattice basis or exact minimality. Hadamard gives only the index bound

    [L : span_Z{w_1,...,w_n}] <= Phi_n^n = exp(O(n log n)).

Coset enumeration is unnecessary for basis completion. Let A=W^-1 L, containing Z^n, and take its upper triangular rational HNF basis. Each diagonal d_i has positive integral reciprocal. If d_i=1, replace that column by e_i. Otherwise d_i<=1/2. Independently round each earlier coordinate to an integer with its original mean and subtract the integer coordinate vector. Membership and the triangular diagonal are unchanged, so equality of covolumes proves the resulting columns still form a basis of A.

If frame energies are at most T, the expected physical energy of rounded column i is

    d_i² q(w_i) + sum_{j<i} Var(rounding_j) q(w_j) <= iT/4.

Conditional expectations make the choices in polynomial bit time. Including d_i=1 gives an actual basis with energies at most max(1,n/4)T. This is established independent-vector-to-basis machinery, not a new SVP result. The [earlier HNF completion](../../TOTAL_COOLING_BOUND.md) gives a coarser polynomial bound; see also Micciancio and Goldwasser, *Complexity of Lattice Problems*, Lemma 7.1 ([book](https://doi.org/10.1007/978-1-4615-0897-7)). The factor of order n still gives no exact-minimum guarantee.

Closing the entire published B(b) ball has a separate output-size obstruction. Put T_B=Phi_n² g. A translate of a ball of radius sqrt(T_B)/2 contains at least its volume divided by covol(L) lattice points. Subtract one of them. The distinct differences lie in the centered ball through T_B, so with V_n the Euclidean unit-ball volume,

    # {x in L : q(x)<=T_B} >= V_n (Phi_n/2)^n
                             = n^(n/2) exp(-O(n)).

This concerns the guaranteed cap, not the smaller actual returned norm or a method avoiding listing. Applying B(b) to the dual gives only cap product T S<=Phi_n^4=O(n^4) for existing exact dual-probe enumeration. These bounds do not exclude better actual outputs or new coupled corrections. The basis completion and volume argument were independently checked.

The endpoint improvement also does not identify the first contact: a returned word has a computable crossing time, but that time can be later than the earliest crossing. Consequently the positive dense operation repairs the endpoint weak-word request without resolving exact SVP or uniformly priced first-contact acquisition.
