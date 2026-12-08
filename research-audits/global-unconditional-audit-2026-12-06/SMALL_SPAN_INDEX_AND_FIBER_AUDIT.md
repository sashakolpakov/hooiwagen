# Small measurement index after the gap cut, and what its fibers retain

This is a read-only analytic composition of the ordered-minima gap cut in [RELEVANT_AGREEMENT_CLOSURE.md](../../RELEVANT_AGREEMENT_CLOSURE.md), [short full dual module generators](SHORT_MODULE_GENERATOR_ACQUISITION.md), exact image arithmetic, and elementary lattice duality. No experiment, executable import, candidate computation or frozen edit was performed. The index bound below is positive; it does not identify integer-fiber energy with real quotient energy.

Prior scope matters. [AFFORDABLE_GRAM_FLAGS.md](../../AFFORDABLE_GRAM_FLAGS.md) already acquires exact saturation and a shortest primitive covector in every priced small row span, including after conditioning, without requiring small numerical index. [PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md) already acquires exact joint compatibility and tests completeness of local projection equations. The present composition adds the displayed dimension-only numerical index and explicit lift bounds after the old gap cut; it does not rebrand those earlier acquisition operations or prove their favorable-flag/separator hypotheses uniformly.

## The minimum-preserving input reduction

The initial gap procedure in the cited agreement note checks. Sort the ordered primal B(b) outputs by length and start with the E-span of the first word. Suppose the current span has ordinary dimension D and a full orbit frame of length at most T. If the next indexed output has length greater than `16N T`, the guarantee `length<=Phi_N lambda_(D+1)` and `Phi_N<16N` imply `lambda_(D+1)>T`. Since the existing span already contains D independent vectors of length at most T, every lattice vector of length at most T belongs to it. Otherwise an output among the first D+1 lies outside and enlarges T by at most 16N.

After at most r field-independent choices, the saturated intersection L0 retains every original minimum and has a full rationally independent primal orbit frame of length

    T <= (16N)^r sqrt(mu),

where N and r may be kept as the original dimension and ring rank. L0 is an actual invariant submodule with its inherited metric and marking, not an enlarged lattice. All tests use squared rational lengths. Its construction and original-coordinate lifts have the already charged written-bit cost.

Reacquiring the short dual frame on L0 gives the convenient common bound

    R=11N^3/sqrt(mu)

for every retained dual row and its isometric translates. The centered second seeds satisfy the stronger factor-one-half version; no knowledge of mu is needed by the algorithm to test its actual outputs.

## Saturation quotient and measurement image: exact identity

Select d independent integral dual rows `a_1,...,a_d`, each of norm at most R. Let

    M=sum_i Z a_i,  W=span_R(M),  S=L0* intersect W,
    A(x)=(a_1(x),...,a_d(x)),  Lambda=A(L0) subset Z^d.

Then

    [Z^d:Lambda]=[S:M].                                  (1)

More precisely, `Z^d/Lambda` is canonically the character dual of `S/M`. For `s=sum c_i a_i` in S, the pairing is `sum c_i y_i mod Z`. It is well-defined on both quotients and perfect. Equivalently, S is primitive in L0*, restriction from the integer dual of L0* onto the integer dual of S is onto, and the measurement image identifies with S* inside M*. Smith normal form gives the same nonzero invariant factors. The two quotients must not be treated as the same labeled object without this pairing or a computed Smith map.

The numerical bound strengthens the proposed `(sqrt(d)RT)^d` to

    [S:M] <= (RT)^d
           <= [11N^3(16N)^r]^d.                         (2)

Indeed `S*=projection_W L0`. The supplied primal frame projects to a spanning set in this d-dimensional lattice with lengths at most T. Choose d independent projections; their determinant is at most T^d, so `covol(S*)<=T^d` and `covol(S)>=T^-d`. Hadamard gives `covol(M)<=R^d`, proving (2).

There is a direct integer check: choose d primal-frame words for which the evaluation minor C is nonsingular. Its columns lie in Lambda, so (1) divides `|det C|`; the determinant-of-pairings inequality gives `|det C|<=R^d T^d`. No factorization, principality or integrality of the metric dual Gram is required.

For dependent selected rows, first retain their exact rational relations. The image is a rank-d lattice inside its primitive saturation in the output space. Its saturation index equals the index of the generated row lattice in S, and is bounded using any d independent rows as above. Torsion characters alone do not replace these rational relations.

Thus every selected polylogarithmic-dimensional joint image has numerical quasipolynomial saturation index when r is polylogarithmic. Smith form acquires the image and character pairing exactly, and enumeration of this finite group, if useful, is now priced. Enumerating it does not enumerate the original integer fibers.

## A constructive bound on actual lifts

Let the primal frame be `v_1,...,v_(N0)`, reordered so that `C=(a_i(v_j))_(i,j<=d)` is nonsingular, and put `D=det C`. For each j>d define

    k_j=D v_j-sum_(i=1)^d det(C with column i replaced by A(v_j)) v_i.

These are integral words in ker A. They are independent and span its real kernel, since the original primal frame is independent and D is nonzero. Every evaluation minor has absolute value at most `(RT)^d`; hence

    ||k_j|| <= (d+1)(RT)^d T.                            (3)

This construction uses actual frame words and integer minors, not unknown shortest vectors. It provides a full-rank sublattice of the integral kernel, without asserting that these particular generators saturate it.

For any attained measurement y, exact HNF gives one actual lift x0. Subtract its real orthogonal minimum x_cont in the same affine fiber, and apply exact nearest-plane in the kernel sublattice generated by the k_j. The resulting original integer lift x satisfies

    q(x) <= q_quotient(y)
            +(N0-d)(d+1)^2(RT)^(2d) T^2/4.              (4)

The orthogonal decomposition makes the extra term a squared error; the nearest-plane bound uses the sum of Gram--Schmidt squared lengths. If d=N0 the extra term is zero. The bound is quasipolynomial times mu after the gap cut, and its written-height cost is polynomial in the acquired data AND the supplied target y. An arbitrary attained target need not be short. It is an approximate lift bound, not a through-mu lift or an exact affine-CVP oracle.

## Index one still permits a growing fiber-energy gap

Take the canonical unary lattice `O_E`, with `E=Q(zeta_(2n))`, n>=4 dyadic, and its usual coefficient metric. Over `K=Q(i)`, write `z=sum_(j=0)^(f-1) x_j zeta^j`, where f=n/2 and `x_j in Z[i]`. The metric is `sum_j |x_j|^2`; the marking is the original isometric multiplication by zeta. Its minimum is one and it has a full primal frame of length T=1.

For an even integer k>=4, consider the single Gaussian reading

    ell(z)=x_0+k x_1.

Its two real rows have norm `sqrt(1+k^2)`. Its image is ALL Z[i], so the row lattice is already saturated and the joint torsion quotient has order one. Choose k=n, for example; it obeys the stated acquired-row norm bound and has polynomial numerical size.

For the attained value `y=k/2`, real orthogonal projection gives

    q_quotient(y)=k^2/[4(1+k^2)]<1/4.

But its exact integer-fiber minimum is `k^2/4`. To see this, write `x_1=a+ib` and `x_0=k/2-ka-ikb`. The contribution is

    k^2(a-1/2)^2+a^2+(k^2+1)b^2,

minimized at a=b=0; all other source coordinates are zero at the minimum. Thus at the actual incumbent cap B=1 this quotient point is cheap but has no through-cap original lift. The discrepancy grows despite trivial torsion, a canonical cyclic marking and the strongest possible primal-frame bound. The example satisfies the relevant width premises; it is not claimed to be forced by a particular approximate-vector implementation.

This is a quantitative specialization of the existing [projected-fiber distinction](PROJECTED_FIBER_COST_AND_CONDITIONING.md), not a hardness family. Adding the x_1 coordinate repairs this particular example and makes its two-coordinate optimization elementary. The point is that enumerating characters of the current image, or saturating polynomials on that unchanged image, does not supply the missing fiber energy. A strict integer-valued whole-quotient-ball equation must also vanish at this attained cheap quotient point.

## An exact small-quotient projector and contraction

Here is one concrete operation bought by the numerical bound, beyond a bit-sized HNF membership test. This is standard finite-group Fourier projection, equivalently group-algebra dynamic programming; the composition above supplies its uniform numerical state bound. It is not a new Fourier identity or a replacement for the earlier paired-frame compatibility procedures.

For independent selected rows, compute the finite group

    G=Z^d/Lambda,  |G|=I<=(RT)^d,

and the classes g_i of the coordinate vectors by Smith form. The exact projector is

    1_Lambda(y)=(1/I) sum_(chi in G-hat) product_i chi(g_i)^(y_i).   (5)

Thus the membership tensor has a separable character representation with I terms, and ALL its characters can now be listed within the numerical quasipolynomial budget. Under the pairing in (1), these are precisely the classes in S/M. If cyclotomic arithmetic is used, its exponent divides I and its field degree is at most I; those costs must be charged. There is a simpler implementation using only rational arithmetic, as follows.

Let each coordinate have a supplied finite integer alphabet E_i and rational weights w_i(t). Return zero immediately if any alphabet is empty. Otherwise, in the group algebra Q[G], form

    F_i=sum_(t in E_i) w_i(t) [t g_i].

Starting with the unit at group element zero, multiply successively by these sparse factors. The coefficient of zero in their product is exactly

    sum_(y in product_i E_i) 1_Lambda(y) product_i w_i(y_i).       (6)

Every update is a shift-and-add on an array of I rational coefficients. The operation uses at most `O(I sum_i |E_i|)` rational arithmetic operations and O(I) working entries, besides the supplied alphabets. A translated image condition `y in y0+Lambda` is obtained by reading the coefficient of the class of y0. No root-of-unity approximation or cancellation test is needed.

The bit cost is polynomial in the complete written weight data, the alphabet entries, d, and log I per rational operation. For example, choose a common denominator for the weights of each factor and retain the product denominator: its bit length is bounded by the sum of the input denominator lengths, while numerator growth adds only the corresponding weight-size and `sum_i log |E_i|` bounds. Enumeration and indexing of G use its Smith coordinates. Consequently the whole operation is quasipolynomial when d and r are polylogarithmic, the total alphabet size is quasipolynomial, and the written weight data have the stated input-bit bound.

Multiplying w_i(t) by a supplied integer power t^alpha_i gives exact membership-weighted monomial moments by the same procedure. A supplied sum of L separable terms costs L such contractions. In particular a polynomial represented by its written monomials is allowed, with its monomial count, degree and evaluation-bit growth charged. Arbitrary dense energy weights, an exponentially long energy generating function, or a large tensor-intermediate representation are not covered merely by calling them weights.

For dependent readings, retain their exact rational linear equations as well. Formula (5) describes torsion membership after choosing coordinates on the primitive output saturation; it does not discard those equations. A product alphabet in the original dependent coordinates need not remain a product alphabet in the chosen coordinates. Its resulting representation or separate equation enforcement must be priced.

This supplies an exact arithmetic filter and contraction for EVERY priced small chosen span, rather than an assumed favorable quotient. Scalar-box enumeration, short-covector acquisition in the span, and HNF saturation were already available. Composing many such filters still requires a proved bound on separator sizes or tensor-intermediate sizes, together with the appropriate original fiber energy. The order-one example above shows why the numerical quotient bound alone cannot supply that last item.

The same index proof also applies to the earlier filtered tight paired frames: that construction supplies primal-frame length `poly(N) sqrt(U)` and dual-reading length `poly(N)/sqrt(U)`. Its small-image quotient orders therefore already have this type of numerical bound. The explicit group-algebra implementation above is a clarified consequence and a composition with the present full-input gap cut, not new family coverage.

## Consequence for the next operation

The gap cut removes a genuine original-height obstruction to enumerating small joint arithmetic quotients and supplies the explicit lift bound (4). These are constructive positive statements. They do not prove that a selected image separates expensive lifts at the exact minimum threshold. An exact continuation must retain conditional fiber energy, add measurements that certify it, or verify a complete separator/energy decomposition such as the criterion in [SHORT_FULL_DUAL_FRAME_GLUING.md](SHORT_FULL_DUAL_FRAME_GLUING.md). Uniform selection or recursive progress is not established by (1)--(4), and this example does not exclude such a procedure.

## Completed review

Root and the Socratic peer independently full-read the gap, index, image, Cramer-lift and fiber arguments. Root and the independent proof auditor also full-read the appended Q[G] projector/contraction, including exact rational bit costs and the prior paired-frame qualification; all passed. The proof auditor authored the base note and reviewed the peer's addition. These were analytic and source-only reviews: no experiment, executable import, candidate arithmetic or historical verification was run. The result supplies concrete numerical bounds and a standard exact local contraction, with no claim of new family coverage or a solved global readout bottleneck.
