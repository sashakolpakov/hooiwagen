# Preparing physical words from certified empty tag values

Fix an original lattice threshold or grade. Encode its feasible nonzero words injectively as vectors in a prime field `F_q^m`. For a general integral Gram matrix, a known incumbent and the diagonal entries of its inverse Gram matrix bound every coordinate, giving a canonical binary encoding of polynomial bit length. The final verifier checks the encoding, energy and original lattice membership.

An input computation returns a bit R(u,s) for a direction u and a symbol s. A one certifies that **every feasible word has u·x different from s**. A zero is an abstention. Each query can select its own tower window. For example, keep necessary lattice checks, add a mod-q counter to the physical energy computation, and report a rejection if the relaxed tagged grade is empty. A time limit can return zero. Any union of sound rejections stays sound. The cost includes the chosen window computation and its counter.

## The initial state

Prepare the uniform state on (u,s), compute the bit, apply its sign and uncompute. Apply a negative Fourier transform to both registers. Write F=1−2R and δ=E R for uniform inputs. For any proposed word x, put H_x(c)=E_u F(u,c+u·x). With Fourier coefficients normalized by the domain size, substitution gives

    Ĥ_x(k) = F̂(−kx,k),       Ĥ_x(0) = 1−2δ.

Fourier inversion at c and Cauchy–Schwarz give the probability of measuring (−kx,k) with k nonzero as

    Σ_{k≠0} |F̂(−kx,k)|² ≥ 4 |δ − E_u R(u,c+u·x)|² / (q−1).

For each genuine word take c=0. Soundness gives **at least 4δ²/(q−1) probability of decoding that particular word**, including the probability of a nonzero last frequency. Divide the first register by the negative last frequency and check the physical candidate. Distinct words have disjoint frequency lines away from their origin. No optimum, source word, isolation outcome or correctly predicted symbol enters the preparation. For a reversible stochastic computation, the zero-work component after uncomputation contains its mean sign and gives the same lower bound. Approximate state preparation and Fourier transforms require additive error below the intended success bound.

There is a classical version for binary physical digits. For a prefix b of length j, define its mass as the sum of |F̂(−kb,ξ,k)|² over k≠0 and every suffix frequency ξ. Draw independent uniform prefixes u,u′, a shared suffix v, and independent uniform c,c′. Parseval on (v,c) shows that the expectation of

    F(u,v,c+u·b) [F(u′,v,c+u′·b) − F(u′,v,c′+u′·b)]

is the prefix mass. Here F(u,v,s) uses the concatenated direction (u,v). At each depth the masses sum to at most one. For a threshold τ, estimate to error τ/4, extend both children of retained prefixes and retain estimates at least τ/2. With simultaneous confidence 1−η this keeps every leaf of mass at least τ, with at most 4/τ retained prefixes per depth. Cap at that width, use fresh samples and choose their count by a union bound over the bounded number of adaptive calls. The query count is polynomial in m, 1/τ and log(1/η). [Classical Fourier prefix search](https://epubs.siam.org/doi/abs/10.1137/0222080)

## Exact lists from small-field trace queries

Let Q=q^r. Fix a basis θ₀,…,θ_{r−1} of F_Q over F_q and pack each consecutive block of r digits into one field coefficient. The resulting polynomial P_x(T) has degree at most d=ceil(m/r)−1, with zero padding in the last block. At N distinct evaluation points λ and every β in F_Q, query the small-field tag with components

    u_{ir+j} = Tr(β θ_j λ^i).

The correct tag for a genuine word is Tr(β P_x(λ)). Keep the explicit list L_λ of v in F_Q for which R(u,Tr(βv))=0 for every tested β. Missing probes count as abstentions. This costs at most NQq binary queries and O(NQ²) trace-value lookups, with the coordinate arithmetic charged as well. An empty list certifies that the physical branch is empty.

For a nonempty list let s_λ be its size and let δ_λ be the fraction of all (β,s) rejected there. For uniform independent β,s, the indicators [Tr(βv)=s] are pairwise independent for distinct v by nondegeneracy of the trace pairing. Their sum over the list has mean s_λ/q and variance s_λ(q−1)/q². Rejection implies the sum is zero. The one-sided variance bound gives

    δ_λ ≤ (q−1)/(s_λ+q−1).

The same argument with the ordinary dot product bounds the uniform rejection density if the original direction space has s_λ distinct genuine words.

Set I=Σ_λ 1/s_λ. The following certificate recovers **all feasible words** from the observed lists. For d=0 intersect the lists directly. For d≥1 choose multiplicities a_λ≥0 and an integer weighted degree D<Σ a_λ. Search for a nonzero bivariate polynomial A(T,Y) using monomials T^i Y^j with i+dj≤D, vanishing to order a_λ at every (λ,v) with v in L_λ. Hasse derivatives impose at most Σ s_λ a_λ(a_λ+1)/2 homogeneous linear equations. For every compatible P, the prescribed zeros with multiplicity of A(T,P(T)) exceed its degree. Thus Y−P(T) divides A. Extract these factors, decode and verify the original words. A complete finite list certifies emptiness or gives uniform physical preparation by index loading. [Multiplicity interpolation for Reed–Solomon decoding](https://www.site.uottawa.ca/~zhcheng/RS_soft_decision.pdf)

**The observed condition I>d suffices.** Take C=ceil(4(N+1)/(I−d)), a_λ=floor(C/s_λ), and D=Σ a_λ−1. Then D≥CI−N−1>0. Twice the number of constraints is at most C²I+CN. The weighted triangle gives at least D²/(2d) monomials. The inequality CI(I−d)>2I(N+1)+dN implies (CI−N−1)²>d(C²I+CN). The resulting nonzero polynomial can therefore be found by linear algebra. Its construction and readout are polynomial in the numerical table size, m and C. A very small positive margin I−d incurs its stated cost.

A deterministic coefficient extraction at this field size divides out the common T-content and tries the roots v of A(0,Y) for the next digit. Substitute Y=v+TY′ and divide out the new T-content at each child. If v has multiplicity h, the coefficient of (Y′)^h has T-order exactly h before division and all higher-degree coefficients have order greater than h. The new specialization therefore has degree at most h. This bounds the number of active branches per positive depth by deg_Y A. At depth d+1 check by polynomial substitution, then by the original verifier. [Coefficient lifting and scalar-curve readout](PERTURBED_NATIVE_VALUES.md)

Independently, if M>0 outer polynomials pass, at each position at least M²/s_λ−M ordered pairs of distinct polynomials agree. Any pair agrees in at most d positions. Hence I>d gives M≤(N−d)/(I−d).

## Finding an informative table

If the rejection predicate on uniform full directions has density δ, a single uniform shift u₀ of all query directions gives an empirical mean rejection density with expectation δ. It is at least δ/2 with probability at least δ/2, since densities are at most one. Every true word acquires the fixed unknown intercept u₀·x. Run all q intercepts against the same table, using the list test at c+Tr(βv). For each intercept the rejection density and its bound on the list sizes are unchanged. Empty arms can be dropped. The remaining arms have I≥N δ_emp/(q−1). Choosing N with Nδ/(2(q−1))≥d+1 thus gives, on an observable successful trial, COMPLETE recovery with a unit interpolation margin. Choose the extension field large enough for that N. Constructing a field by enumerating degree-r irreducibles is polynomial in numerical Q. Width, field size, repetitions and original verification are all charged. The shift changes what is tested and requires a uniform-direction predicate with the asserted density.

When the numerical costs are quasipolynomial, a successful table also solves all remaining cycles in that branch. The operation applies to each threshold it certifies. A worst-case exact minimum via threshold search requires affordable decisions on the thresholds visited. On a known first occupied grade, the Fourier measurement alone gives a bounded-error witness with the stated probability. An all-input bound on the tower work needed for informative rejections, or a guaranteed preserving cut after these tests abstain, remains open.

## Using the original tower and its invariant tags

The encoding can consist of the bits of an orbit invariant if a complete value has an affordable physical inverse. A rejection must hold for every invariant value attained by an original word on the grade. The Fourier and trace constructions then place the probability bound on each orbit, preserving signed rotations. One available invariant uses the coefficients of f³σ₋₃(f). In higher module rank the first nonzero field coordinate and its cross products with the others complete the tag. The inverse and bit heights are given in the [rotation-invariant tag construction](ROTATION_INVARIANT_QUARTIC_TAG.md). Testing absences on an outer Gaussian annulus can abstain even when the attained values are sparse.

A concrete supplier works on the physical validator. Express its Boolean circuit with physical bits b, auxiliary gate variables, gate equations over F_q, Boolean constraints and the accepting output. Let T,S be indeterminates and append the equation S−P_b(T)=0 where P_b(T)=Σ_i b_i T^i. Over F_q(T,S), solve a bounded-degree linear system for the identity 1 as a sum of equations times polynomial multipliers. Degree refers to the circuit variables. If the system succeeds, clearing denominators yields a nonzero D(T,S) in the ideal over F_q[T,S]. For each genuine b, specialize to its actual accepting transcript and put S=P_b(T). This gives D(T,P_b(T))=0 identically. Read all candidate polynomials from D by the coefficient procedure above and verify. This prices the entire branch, including its auxiliary carries. For a bounded-fanin circuit of size h, the degree-k matrix has h^O(k) rows and columns. The denominators can be taken as minors of that matrix. Their bivariate degrees and dense coefficient sizes are polynomial in its written size and the tag degree. Failure at the chosen degree leaves the branch unresolved.

## Replays

At n=4, p=41 and ω=3, the coefficient norm of X−3 gives the input cap 10. Before inspecting energies, choose a grade uniformly in 1,…,10 and choose a possible positive maximum digit uniformly for that grade. Signed rotation can put such a digit first. The predicate on the three free digits retains the exact grade, the maximum digit bound, and a necessary centered prime-carry test modulo either 5 or 7 selected by the mask. An independent direct transform checks every measurement probability. The grade-seven arm returns (2,1,1,1) with probability 54464/390625, about 13.94%. Including the grade and digit choices gives initial ground probability 27232/1953125, about **1.394%**. A fixed-symbol projective measurement followed by a scale check gives 1732/78125, about 2.217%, with the same prior. These are probabilities of the ideal preparation calculated classically. [Phase and full normalization replay](../code/experiments/rejected_tag_state.py)

The deterministic version takes q=5 and Q=25. On the winning arm, 21 of 25 positions retain two symbols and four retain three. Thus I=71/6. At d=1 the collision bound allows at most two compatible affine polynomials. Four interpolations through two positions recover both and the original prime check accepts one. Across the eight arms through grade seven, 968 small mask computations took 14,762 digit transitions. This certifies all six lower positive grades empty and recovers the minimum. Directly intersecting the two complete small relaxations also leaves two candidates on this fixture. [Trace-curve replay](../code/experiments/trace_curve_targets.py)

For a separate positive scalar reading, the mod-seven relaxation made 1,799 ordinary queries over seven grades. On grade seven, 67 of 257 values matched the ground polynomial at its true intercept. Three polynomial candidates survived interpolation and original verification kept the single word (−2,−1,−1,−1). At this anchor the true optimum also minimizes the unrestricted grade. This replay measures tolerance of wrong scalar replies. The finite-table certificate above supplies exact lower-grade exclusions. [Scalar readout replay](../code/experiments/perturbed_curve_readout.py)

## Choosing an orientation before a favorable window is known

A polynomial-size family of additive tags isolates one representative of **any fixed minimizing orbit on every input**. Suppose J acts isometrically, J^n=−1, and n is dyadic. Work in an integral basis of the J-stable lattice L of dimension h. A minimum is primitive, so its image in L/3L is nonzero. For 0<i<2n the polynomials X^i−1 and X^n+1 are coprime over F₃. Indeed every root of the latter has order exactly 2n. Thus J^i−1 is invertible on L/3L. All N=2n signed rotations of the minimum are distinct in these ternary coordinates, including at module rank greater than one.

For distinct keys in F_q^h, choose the least A=q^k≥4N and the least q-power Q≥max(A,4N(h+1)). Use a fixed surjective F_q-linear projection π from F_Q onto k coordinates. For independent uniform λ,β in F_Q define

    φ(v) = π(β Σ_{i=0}^{h−1} v_i λ^i).

Two distinct keys collide with probability at most (h−1)/Q+1/A, by the univariate root bound and uniformity of β times a fixed nonzero element. Choose an independent uniform A-valued target a. If Z orbit members hit the target, E Z=N/A and E[Z(Z−1)]≤N(N−1)((h−1)/Q+1/A)/A. Hence

    Pr[exactly one representative] ≥ E Z − E[Z(Z−1)] ≥ N/(2A) > 1/(8q).

All Q²A charts are computable from the input. For q=3 the selected hash is one additive register of size A<24n in original integral basis coordinates. An additive transfer can include that register and charge its joins. A solver relying on isometry of its feasible domain needs a separate justification to impose an affine pin inside the solver.

There is also an invariant expression for the selected ternary vector. Sum J^j v times the indicator that φ(J^j v)=a over 0≤j<2n. This indicator is the product over the k ternary equations of one minus the squared difference. The result is a rotation-invariant polynomial of degree at most 2k+1. On a singleton it is exactly the selected representative modulo three. Full physical bits can be summed against the same indicators, charging those bit functions. Other orbits can still share the bucket.

## Ground mass when the relaxed set changes with the queried mask

For a fraction η of the original directions u, suppose an affordable tower window has a relaxed set Y_u of at most W distinct fully decodable keys, containing every true key. It must price the auxiliary hash pin and the requested tag value exactly within the relaxation. Both the window and Y_u can vary with u. The computation can try a written menu and take the union of its sound rejections. One member suffices at a good u. The bound concerns keys, so representation multiplicities are free in this count.

Use the hash construction with W in place of N, now on the full encoding. Write ε=(h−1)/Q+1/A. For one fixed genuine key x, the event φ(x)=a has probability 1/A and leaves λ,β uniform. At a good u the mean number of distinct surviving tag symbols is at most 1+(W−1)ε, counting x and every other possible hash collision. Thus the mean *global* rejection density of the pinned preparation, conditional on φ(x)=a, is at least η times the positive part of 1−[1+(W−1)ε]/q. Jensen's inequality on the square in the Fourier bound gives, for N distinct genuine minimizing keys in the grade, unconditioned ground probability at least

    [4N / (A(q−1))] · [η max(0, 1−(1+(W−1)ε)/q)]².

The preparation selects one hash and its target before the phase query. The proof fixes a good Y_u independently of that hash. In particular, every unpinned scalar symbol could have appeared at every mask. The argument only uses collisions inside each individual relaxed set. W, η and the cost of the hash-conditioned windows determine the running time. A uniform bound for dense native inputs remains open.

## Reusing a partial list as a volume cut

A table that leaves a large list can still give a preserving cut with explicit cumulative work. Encode the current physical candidates by distinct ranks z in the interval [0,K), with a written decoder. Initially take all fixed-length bit strings, including the invalid encodings left for verification. Suppose a binary linear tag on the bits of z has m output bits and rank m on its lowest ℓ input columns. If z uses fewer than ℓ digits, the interval is small and can be scanned. Let the input computation supply a necessary list of at most (1−ε)2^m tag values. In each aligned block of size 2^ℓ the proportion passing is at most 1−ε. Hence the new number K′ of surviving ranks satisfies K′/K ≤ 1−ε+2^ℓ/K.

Compute K′ exactly by decomposing [0,K) into aligned binary blocks. For each block and each allowed tag value solve a linear system in its free bits. A consistent system contributes two to the power of its nullity. The same computation on each prefix gives rank and unrank for the new interval [0,K′). Append the unrank operation to the decoder, reusing all existing gates. This keeps a single interval and a single growing decoder over successive cuts. As long as K≥2^(ℓ+1)/ε, the contraction is at least ε/2. With uniform lower bound ε, upper bound ℓ, and affordable renewed tag computations on the new rank bits, O(log(K_initial)/ε) iterations followed by at most 2^(ℓ+1)/ε physical checks solve the branch. Even a single excluded m-bit value gives ε=2^(−m). Recomputing a valid rejection on the changed decoder is charged at each iteration. The original affine mask pricer need not remain cheap on these reencoded ranks.

## A preserving lattice cut from one ternary query

On a signed-rotation-invariant original grade, suppose a nontrivial ternary row omits a nonzero symbol. Negation excludes the other nonzero symbol too. Every target therefore lies in the kernels modulo three of the row and all its rotations. Compute their common preimage in the current lattice by normal form. This requires invariance of the target grade, which an affine orientation pin can break.

For n≥4 dyadic, 3 has order n/2 modulo 2n by the valuation of 3²−1 and successive squarings. Each irreducible factor of X^n+1 over F₃ has degree n/2. Thus a nonzero row on the current module generates at least n/2 independent equations. Each successful cut has index at least 3^(n/2).

There is a total bound for these cuts. In original integral coordinates let g>0 lower-bound the smallest Gram eigenvalue. At current rational dimension D any integral sublattice has metric covolume at least g^(D/2) by Cauchy–Binet. Once its covolume exceeds (2^(D/2)√B)^D, reduce a basis by ordinary LLL with parameter 3/4. Some Gram–Schmidt length exceeds 2^(D/2)√B, so the LLL inequalities force the last length to exceed √B. Every affordable word lies in the rational hyperplane spanned by the preceding basis vectors. Intersect its inverse rotations and restrict the current lattice to the intersection. This proper invariant rational space contains every target. At fixed dimension D at most 1+max(0,(D/n)log₃(2^D B/g)) successful index cuts precede this test. Each rank drop removes at least one entire field direction. Each modular cut costs at most 3^D in index. Normal forms within a fixed rational span keep bit heights polynomial in the accumulated log index and its initial basis size. At a rank drop, minors of the reduced basis and its rotations give polynomial-bit equations. There are only constantly many drops at fixed module rank.

At rank one a shortest vector has nonzero projection on both constituents modulo three. Indeed 1±√(−2) have product 3 and generate the two primes over three in the dyadic ring. They are coprime since their sum is 2, and each has absolute norm 3^(n/2). Both are similarities with squared scale 3 in every compatible Hermitian metric. Membership in either multiple of L would give a shorter vector by division. Since L/3L has rank one on each constituent, the rotations of a minimum span the whole ternary module. A nonzero omission on an exact grade in this case certifies that the grade contains no minimum. The oriented queries above can still reject symbols at an occupied minimum.

## A native counter with no guessed target bucket

For the native linear check h_i=ω^i mod p, let the physical words have l¹ norm at most B. Draw uniform κ mod p and form T(y)=Σ center_p(κh_i)y_i. Modulo M allow the residues pc mod M for integer c with |c|≤B/2. This preserves native words since |T(y)|≤pB/2 and p divides their exact T. At any nonzero prime residue r=h·y mod p write T(y)=center_p(κr)+pℓ. Then |ℓ|≤(B+1)/2. For any word at r to pass, center_p(κr) mod M must equal p(c−ℓ) in one of at most 2B+3 residue classes. Since κr is uniform mod p, the probability is at most (2B+3)(1/M+1/p), simultaneously covering all words at r. [Rounded native shell checks](NATIVE_ROUNDED_SHELL_SEARCH.md)

Suppose a fraction γ of mask-symbol pairs have an affordable relaxation whose physical completions at that symbol contain no native residue and at most W distinct foreign prime residues. The price must support adding this register jointly with the existing constraints. Fix one qualifying relaxation per good pair before drawing κ. With a common κ across the phase query, the expected sound rejection density is at least γ max(0,1−W(2B+3)(1/M+1/p)). Jensen gives the square of this quantity times 4/(q−1) as a lower bound on the mass on each true key, even with exponentially many physical completions at the listed residues.

When a fraction η of directions have this W bound across all symbols and every zero-residue relaxed completion is a genuine physical word, one can isolate a target first. Give the b binary digits independent random weights in {1,…,2b}. On a nonempty grade the isolation lemma gives a unique least-weight true key with probability at least one half. Choose a uniform target weight in {0,…,2b²}. Conditional on hitting the isolated weight, at least η(1−1/q) of mask-symbol pairs have no native key in the relaxation. Imposing the weight as an exact counter only shrinks the foreign support. Choose M≥4W(2B+3) if p≥4W(2B+3), and use an exact p counter otherwise. Expected conditional rejection density is then at least η(1−1/q)/2. The prior for obtaining the isolated case is at least 1/[2(2b²+1)]. Charge the bit-weight counter and the extra residue register. A general upper bound for W on a sufficient fraction of input-selected windows remains open.

## Combining local exclusions on the original bits

One can keep the original decoder throughout. On binary physical bits use a mask supported on T with distinct successive powers of two, modulo a prime larger than 2^|T|. A single excluded symbol certifies one forbidden assignment on T if it encodes a binary pattern. Record one such assignment per successfully probed support. Let H be the hypergraph of these supports. Search in bit order and check each forbidden pattern once its support is assigned.

At any prefix the surviving assignments form a family that cannot shatter a subset containing a complete edge, since the recorded pattern never appears. The number of assignments is at most the number of shattered subsets. Indeed, split by the last bit. The shattered sets of the union of the two sections remain shattered. Sets shattered by their intersection can also include the last bit. Induction proves the count. Each shattered subset is independent in H. Hence the number at each depth is at most the number of independent subsets of the full hypergraph. With b bits the entire search tests at most one plus 2b times that count. If every (k+1)-element support has a recorded exclusion, the count is at most Σ_{j≤k} binom(b,j). The supports and all their binary patterns can be probed in b^O(k+1) trials. Thus one sound omission from each such table suffices, even when the remaining local lists each contain all but one entry. Obtaining cheap exclusions on arbitrary original inputs remains a substantive hypothesis.
