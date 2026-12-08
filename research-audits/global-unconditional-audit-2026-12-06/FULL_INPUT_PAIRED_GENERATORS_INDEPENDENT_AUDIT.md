# Independent audit of full-input paired module generators

The parent's full-input composition **passes**. The construction by uniform additive-quotient sampling and centering is already in [PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md), which I read in full. The present refinement applies it directly to a bounded-index submodule acquired from ordered B(b), without a filtration or a tight-metric hypothesis, and gives a success bound independent of the module rank. No new experiment, executable import, compilation or historical replay was performed.

Let the field degree be dyadic n, let the O_E-module rank be r, and put N=rn. Use the primal incumbent B from the [global interval theorem](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md), its true minimum mu, and `a=11N`. The already audited source gives `mu<=B<=a^2 mu` and ordered approximate independent dual vectors.

## The free submodule and its index

At any radius, the rational span of the dual lattice words in the ball is invariant under J. Since `X^n+1` is irreducible for dyadic n, this span is an E-vector space and has dimension divisible by n. The ordinary successive minima therefore occur in n-element blocks.

Greedily choose E-independent rows `b_1,...,b_r` from the ordered B(b) output. The ith choice occurs among its first `(i-1)n+1` rows and has length at most `a lambda_(in)(L*)`. Their full scalar orbits form a free full-rank submodule F. Hadamard and Minkowski's second theorem imply

    I=[L*:F] <= a^N product_j lambda_j(L*)/covol(L*)
              <= a^N N^(N/2).                           (1)

The final constant follows because the Euclidean unit ball contains the cube of side `2/sqrt(N)`. This proof does not assume an integral dual Gram, a principal ideal or a free original module. In particular `log_2 I<=N(4+2 log_2 N)`.

## Rank-uniform probability for r additive quotient samples

Acquire the finite additive quotient `M=L*/F` by Smith/Hermite arithmetic. Sample r independent uniform elements of M and test generation with F by taking all scalar orbits and computing their integer HNF.

For each prime ideal P supporting M, local freeness of L* implies `c_P=dim_(O_E/P)(M/P M)<=r`. CRT maps M onto the product of these residue spaces, so uniform additive samples induce independent uniform samples at the distinct primes. Generation is equivalent to spanning every such space. For residue size q, the probability is

    product_(i=0)^(c_P-1)(1-q^(i-r))
       >= product_(j=1)^infinity(1-q^-j).               (2)

At the unique dyadic prime, the infinite product is at least

    (1/2)(3/4)(1-sum_(j=3)^infinity 2^-j)=9/32>1/4.

At an odd prime, `log(1-u)>=-2u` gives logarithmic loss at most `2/(q-1)`. Every such residue norm is `q=1 mod 2n`, and at most n prime ideals have any one norm. If T distinct odd norms occur, ordering them gives `q_j>=1+2nj`, hence

    sum_(P odd) 1/(Norm(P)-1) <= H_T/2.

Thus the total success probability is at least `exp(-H_T)/4`, with `H_0=0`. Since `T<=log_2 I` and `H_T<=1+log T` for T>=1, this is greater than

    1/[12(1+log_2 I)].                                 (3)

The case I=1 is immediate. This bound is independent of r. It improves the prior note's sufficient fixed-rank estimate without changing its sampling mechanism. The prime factors are used only in the proof; neither sampling nor verification factors I or enumerates its elements.

## Centering, heights and exact acceptance

Represent each sampled coset by an actual integral dual word, express it in the rational orbit basis of F, and subtract the nearest integer from every coefficient. This changes the representative by an element of F and preserves its quotient class. Every centered coefficient has magnitude at most one half, so each centered seed has norm at most `(N/2) max_i ||b_i||`. Isometric scalar translates have the same norm.

Dual transference and the cap bound give `sqrt(B) max_i||b_i||<=a^2 N=121N^3`. The centered seeds therefore have normalized width at most `(121/2)N^4`. Together with the original r seeds, the at most 2r seeds and at most 2N scalar translates obey the convenient uniform bound `121N^4` for N>=2. Generation is tested by an exact orbit HNF. Every accepted result therefore certifies the whole original integral dual.

The centered second r seeds need not be E-independent and need not constitute a second invertible reading frame. The old note adds a multiple of the first frame when that extra property is desired. The interval/SOS construction needs only full generation, so the present simpler version neither requires that shift nor claims the additional invertibility.

Smith quotient coordinates allow exact uniform integer sampling by rejection with constant expected overhead per coordinate; the numerical quotient order is not a loop bound. Together with (1) and (3), the expected number of generation trials and the expected sampling/linear-algebra work are polynomial in N and the written input/output sizes. Centering and quotient lifts have polynomial bit cost. The inherited B(b) acquisition retains its quasipolynomial degree dependence and fixed polynomial original-height dependence.

Repeat-until-accept is a zero-error expected-time procedure. A fixed trial cap gives explicit failure with probability bounded using (3); individual rejection samplers may likewise be capped with explicit failure if a bounded-time interface is required. No failed trial is accepted, and all attempted work must be charged. The final orbit HNF and exact rational width checks suffice for independent acceptance without knowing mu or factoring I.

This supplies a short full dual frame organized into only 2r scalar orbits. It does not prove a small separator, a short recurrence between the orbits, or an affordable minimum-energy readout of their jointly integral interval arrays.

## Full saved-text review

I subsequently read [SHORT_MODULE_GENERATOR_ACQUISITION.md](SHORT_MODULE_GENERATOR_ACQUISITION.md) in full: **PASS**. Its probability and width proofs agree with the preceding independent derivation. Sorting the approximate output by length preserves the indexed upper bounds, since its first j original rows already obey the jth bound.

The additional coordinate-height claim is also correct. An integer dual row has D-coordinates with denominators dividing `I=|det D|`; after centering, each numerator is bounded by I/2. Their bit length is therefore `O(1+log I)=O(N log(N+1))`, independent of original metric height. In these coordinates scalar rotation is a signed block permutation, so it preserves this coefficient bound. This does not bound the transformed energy's coefficients independently of the original input, and the note keeps that distinction explicit.

The resulting SOS uses at most 2N scalar orbit measurements, has the previous degree `484N^4+2`, and costs `O(N(N+m))=O(N^5)` direct circuit operations. Its strict cap bound, exact cyclic symmetry, full-dual integrality and radical independent-equation presentation all follow with the stated constants. Thus the membership circuit in the acquired D-grid has coefficient bit height polynomial in N; minimum-energy selection over its finite locus remains separate.
