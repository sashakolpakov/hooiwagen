# Exact decoding from a hidden banded cyclotomic metric

Let R=Z[ζ] for ζ of order 2n and n dyadic. The input is a positive integral Gram matrix G and an integral isometric action J of ζ on a lattice L of integer dimension n. Its written basis can be arbitrary. Suppose **some** R-generator e of L has profile

    h = c₀ + Σ_{j=1}^w c_j (ζ^j + ζ^(−j)),       h(ζ^a) ≥ c₀/κ for every odd a.

Here c₀=q(e)>0 and κ≥1. Neither the generator, the profile, its coefficients nor a change of basis is supplied. The c_j have arbitrary bit length. The degree, the binary input (including a rational target when applicable), and upper bounds on w and κ suffice. There is a deterministic classical algorithm for exact shortest vector and arbitrary-target closest vector in

    2^{O(w² + w log(2+nκ))} poly(input bits).

For w=0 cube recognition suffices. For bounded w and polynomial κ the entire algorithm is polynomial. For w=O(log n) and polynomial κ the time is exp(O(log² n)) times a polynomial in the written bit length. The bandwidth is taken in a single hidden power basis of a free rank-one module.

## An unconditional polynomial-time class with arbitrary weights

Suppose the hidden coefficient Gram has bandwidth w and is weakly diagonally dominant, so c₀≥2Σ|c_j|. The spectral hypothesis then follows automatically, even at equality. Put δ=c₀−2Σ|c_j|. At a primitive 2n-th root z,

    h(z) = δ + Σ |c_j| |1+sign(c_j) z^j|².

For 1≤j<n, z^j is separated from either sign by angular distance at least π/n. Each nonzero summand has its squared factor at least 4 sin²(π/(2n)) ≥ 4/n². Therefore h(z)≥(2/n²)c₀, uniformly in the signs and the relative or absolute sizes of the coefficients. A hidden finite-range weighted difference form, such as aI+b(2I−J−J^(-1)) for arbitrary nonnegative integers a,b not both zero, is an example. Fixed w gives deterministic polynomial time for both exact SVP and arbitrary-target CVP. Logarithmic w gives exp(O(log² n)) time. The earlier [hidden diagonal dominance theorem](HIDDEN_DIAGONAL_DOMINANCE.md) gave quantum shortest-vector recovery allowing arbitrary lags; the locality hypothesis here also permits deterministic recovery and closest-point search.

## The profile ideal without a generator

Divide the Gram by the gcd of all its entries, a basis-independent positive integer. This preserves minimizers and closest points. In the true power basis that gcd is precisely the content of the coefficients c_j whenever 2w<n. The large-band case n<8(2w)² can instead be solved immediately by deterministic single-exponential exact lattice algorithms. [Micciancio and Voulgaris](https://doi.org/10.1137/100811970)

Using the written basis, compute all values H(x,y)=Σ_{k=0}^{n−1}〈x,J^k y〉ζ^k for pairs of basis vectors. The ideal ν they generate inside R is independent of the basis. In the unknown basis e it equals hR: for x=ae, y=be the formula is H(x,y)=h a·bar(b), and H(e,e)=h. Integral arithmetic computes a basis of ν in polynomial bit time. The cross pairings are included.

Try the possible bandwidths through the supplied bound, verifying each claimed model. At the true bandwidth write m=2w and t(X)=X^w h(X), a primitive integer polynomial of degree m with t(ζ)R=ν. Intersect ν with the rational span of 1,...,ζ^m by integer linear algebra. Apply ordinary LLL in the coefficient Euclidean norm to this dimension-(m+1) lattice. Its first nonzero vector p satisfies ||p||₂≤2^{m/2}||t||₂ since t belongs to the lattice. Exact shortest-vector search in the slice also works and is used in the finite replay. We identify polynomials of degree at most m with their power-basis vectors. Their representatives are unambiguous since m<n.

## Recovering the profile even when its coefficients are large

Let d be the primitive polynomial gcd of t and p, choosing signs arbitrarily, and write t=d g, p=d v in Z[X]. The polynomial g is primitive. Gauss's lemma justifies the integral divisions even when p has content. The polynomials g,v are relatively prime over Q. At ζ one has v(ζ) in g(ζ)R, because p(ζ) is in t(ζ)R.

Write M(b) for the Mahler measure of a nonzero polynomial b. We use its multiplicativity and M(b) ≤ ||b||₂ ≤ ||b||₁ ≤ 2^{deg b}M(b). The first inequality follows by averaging the logarithm of |b| on the unit circle, Jensen's inequality and Parseval. The last follows by expanding the factored polynomial. Consequently

    M(v) / M(g) = M(p) / M(t) ≤ 2^{3m/2}.

Positive definiteness gives |c_j|≤c₀ by Cauchy–Schwarz, hence M(t)≤√(m+1)c₀. Since |d(ζ^a)|≤2^m M(d), the spectral hypothesis gives at every embedding

    |g(ζ^a)| ≥ M(g)/A,              A=2^m √(m+1) κ.

For nonconstant g let r=Res(g,v)≠0. The Sylvester determinant bound gives |r|≤(2^{2m}M(g))^{2m}: the two row types have lengths at most 2^m M(g) and 2^{5m/2} M(g), with at most m rows of each type. Its Bézout identity shows that r annihilates R/g(ζ)R, since v(ζ) belongs to g(ζ)R. For every prime ℓ, primitivity ensures that g mod ℓ is nonzero. Thus R/(ℓ,g(ζ)) has dimension at most m over F_ℓ, being the quotient of F_ℓ[X] by g mod ℓ and X^n+1. Every ℓ-primary part of R/g(ζ)R has at most m generators and exponent dividing r. Hence

    (M(g)/A)^n ≤ |N_K(g(ζ))| ≤ |r|^m ≤ (2^{2m}M(g))^{2m²}.

If M(g)>A², the leftmost term exceeds M(g)^{n/2}, and the rightmost term is at most M(g)^{4m²}. This is impossible for n≥8m². Constant g has absolute value one by primitivity. The coefficients of both g and v therefore have magnitude at most 2^{5m/2}A², independently of the numerical heights of c₀,...,c_w.

Enumerate nonzero integer polynomials g,v of degree through m and coefficients through this bound. For each pair try t=p g/v by exact division. This takes 2^{O(m²+m log(2κ))} poly(input bits). Discard candidates failing integrality, symmetry, bandwidth, positivity or the spectral inequality. The true t occurs for at least one pair.

## Recovering a basis and optimizing in it

Make a rational ideal chart (I,q_α) of the written lattice: choose a nonzero rational direction and its first n powers under J as a rational basis, express the written lattice in that basis, and read α from the profile of that direction. For a candidate h, test (h)=ν=α I·bar(I) and total positivity. Use the deterministic prescribed-generator algorithm with ideal I and required absolute square h/α. A successful answer gives e in the written coordinates with Re=L and q(e)=c₀. The basis (e,Je,...,J^{n−1}e) and its entire Gram can be verified by integer matrix multiplication, and positivity of h−c₀/κ at the embeddings (allowing equality) by exact rational linear algebra on the corresponding semidefinite Gram. Reject any candidate that does not meet the promised parameters. Every verified model describes the entire input exactly, so any one suffices. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

In this basis, q(x)≥(c₀/κ)||x||₂² and q(x)≤(2w+1)c₀||x||₂² by the coefficient or spectral bound. For SVP the basis element 1 supplies the cap c₀. Limit each integer coordinate to magnitude at most √κ. For CVP let u be the target in the recovered basis. Rounding its coordinates to nearest integers supplies a point through cost (2w+1)c₀ n/4, so any closer point has each coordinate within √((2w+1)nκ)/2 of the corresponding target entry. Large integer parts of a target contribute only their bit lengths; subtract them first.

Each energy is a sum of terms involving pairs of sites at cyclic distances at most w, with the negacyclic sign on wrapping edges. Fix the first w integer coordinates in their allowed intervals. Sweep through the others, storing the last w values and the smallest accumulated cost for each such state. Add local terms when their later endpoint is introduced and add the wrap terms using the saved initial coordinates. The pairwise factors may have either sign; minimizing over all available predecessors is exact. For SVP store also whether a nonzero coordinate has occurred. A backpointer per state recovers an attaining vector. If the interval lengths have maximum W, the work for all starts is n W^{2w+1} poly(input bits). This counts the join across the ends. The coordinate bounds prove completeness for any supplied rational target and preserve exact ties in selecting one witness. The polynomial bit length follows from the exact input chart, finite windows and addition of polynomially many rational local costs with a common denominator.

Combining profile reconstruction, recognition and the cyclic dynamic program proves the time bound above. Reconstruction is needed for arbitrary written bases. The finite-range dynamic program alone applies when the coefficient basis is supplied. The [full-degree two-orbit example](FULL_DEGREE_PHASE_PAIR.md) has w=10 and κ≤268/51 from its integer sum-of-squares certificate. Its hidden presentations are therefore covered regardless of the degree of a phase between its two shortest orbits. All claims here concern free rank one and a band of consecutive shifts, possibly after trying the odd power relabelings of the marked root at polynomial extra cost. Generic small-rank module SVP is still open.

## Two-sided finite-index comparisons, including nonfree inputs

The same solver can start from an arbitrary rank-one module L. Suppose there is a scalar-stable free lattice E in its rational span whose inherited metric has a generator with the preceding parameters. Put N=L∩E. If a=[L:N] and b=[E:N] are at most H, then exact SVP and arbitrary-target CVP on the original input take

    H^{O(1)} 2^{O(w²+w log(2+nκ))} poly(input bits)

deterministic classical bit operations. Neither E, N nor a chart is given. Thus H may itself be quasipolynomial in n.

In any rational rank-one ideal chart, N=𝔞L=𝔟E for integral ideals 𝔞,𝔟 of norms a,b. Enumerate both through norm H and try E=𝔟^(-1)𝔞L; compute the actual intersection and check its indices. This is the repo's [two-index comparison construction](COMMENSURABLE_ORTHOGONAL_SVP.md). The number of prime ideals over a rational prime p is at most 2p in every dyadic degree: for p odd, use the order of p modulo 2n and repeated squaring, which give at most 2^{v₂(p−1)} or 2^{v₂(p+1)} according to p modulo four. There is one prime above two. Thus ζ_K(3) is bounded by an absolute constant using the Euler product, and there are O(H³) integral ideals through H. Sieve primes up to H, factor X^n+1 modulo each odd prime by a deterministic algorithm polynomial in p and n, and enumerate bounded-norm products in sorted prime order. All this costs poly(n,H). Clear rational Gram denominators and normalize content separately on each E before running recognition. Scaling for recognition preserves the original optimization.

In a recognized chart identify E with R in the coefficient Euclidean metric. The index-b lattice N contains a nonzero vector of squared coefficient norm at most n b^{2/n} by Hermite's bound. Its first n signed rotations are independent, belong to N and have the same norm. Consequently every real target is within squared coefficient distance n² b^{2/n}/4 of N: express it in this real basis and round independently to integers with unbiased choices. The expected squared error is at most one quarter the sum of the n squared basis lengths. This is an existence bound, so finding that vector or that basis is unnecessary. The same covering estimate holds for every translate of N.

Enumerate representatives t of the a cosets L/N. For each t, optimize on t+N by shifting the target and running the preceding band dynamic program on integer coefficients in E. Add one state in the finite group E/N of size b, adding the residue of each integer times its power-basis element when it is read, and require terminal residue zero. For CVP, the covering estimate and the upper and lower spectral bounds prove it suffices to take coefficient windows of length O(1+n b^{1/n} √((2w+1)κ)). For SVP use the same CVP calculation on the nonzero cosets. On N itself require a nonzero word, using the short-vector bound n b^{2/n} for its squared coefficient norm as an incumbent in the upper spectral metric. This also fits the displayed window up to an absolute factor. Keep the best over the cosets in the original Gram. The factor contributed by b inside the width-(2w+1) dynamic program is b^{(2w+1)/n}, bounded by an absolute power of b. The finite-group state and all cosets cost only further polynomial factors in H. Thus the bound retains polynomial dependence on H even as w increases.

## One algorithm without parameter advice

The displayed bounds are instance guarantees. The algorithm can run on G,J and the target without being told that a suitable chart exists, what its width is, or how large its indices or spectral ratio are. At stage k, try all w≤n/2 and κ=2^j, H=2^i with i,j≤k+1; allow each attempt 2^k elementary steps. Run ordinary exact SVP/CVP under the same increasing budgets. Only accept a chart after its basis, Gram, spectral lower bound, and intersection indices have been checked. A completed decoder on any such chart solves the original instance. Generic exact search always terminates. For every genuine witness, the first stage large enough for the rounded-up bounds and the corresponding decoding time suffices. The extra polynomial factor in n and the logarithm of the running time preserves the stated complexity classes. The scalar cube is handled separately at w=0.

## Why the determinant alone does not extend the argument to higher rank

The [homogeneous-cycle reduction](HOMOGENEOUS_INTEGER_CYCLE.md) gives a precise test for a proposed extension. In its explicit basis the ordinary split evaluation graph has energy

    ||(t−ζ)u − Σ_{i=2}^s w_i y_i||² + Σ_{i=2}^s ||y_i||².

The spectral matrix is B(z)*B(z), with first row (t−z,−w₂,...,−w_s) and remaining rows the last s−1 coordinate vectors. It has bandwidth one. Its determinant |t−z|² lies between (t−1)² and (t+1)², independent of all the weights. At t≥2 this determinant has minimum at least one fifth of its mean t²+1. Nonetheless, at fixed rank s=2r the repository reduction uses precisely this family (or the equivalent nonzero-cycle objective with its protected separating weights) to represent arbitrary rank-r dyadic exact SVP. On the protected reduction a shortest graph word has nonzero cycle, as the zero-cycle fibers exceed the transported optimum. For the all-weights rank-two formulation the cited theorem also gives the direct polynomial-time fallback when that separation fails.

Thus bounded bandwidth and a well-conditioned *determinant* already hold on a target for the general problem. For s>1 the individual eigenvalues can have arbitrarily large ratios: even at s=2 the (2,2) entry is 1+w₂² while the determinant is independent of w₂. The scalar profile lower bound used to truncate the windows in this proof controls every eigenvalue only in rank one. Any higher-rank extension using only this determinant would have to supply an additional argument for the original uniform optimization problem.

## Exact checks

In two scrambled presentations the [PARI/GP replay](../code/experiments/hidden_band_metric_recovery.gp) computes the shortest polynomial in the ideal slice and checks each resulting generator and Gram back in the input coordinates. At n=64, w=1, the coefficient parameter has 90 bits. The cyclic trellis recovers SVP and a closest point that ordinary coordinate rounding misses. At n=128, w=2, the shortest polynomial does not itself give the profile. Multiplying it by (X²+X+1)/(X²−X) recovers the input model, with squared minimum 2361183241434822606860. These finite checks use LLL to propose a generator and verify it exactly. The complexity theorem uses the deterministic prescribed-generator algorithm. At n=128 the comparison checks exact reduced-coordinate boxes.

An [independent finite-index recurrence](../code/experiments/band_two_index_cvp.py) compares the coefficient/syndrome dynamic program against direct physical-coordinate enumeration on P/bar(P) at p=17 in degree four, where both comparison indices are 17. It checks SVP and two rational targets, obtaining squared energies 867/289, 148/289 and 165/289. Here the comparison lattice is supplied to the recurrence; the scrambled tests above exercise profile acquisition separately.

A complementary [quantum sparse-profile theorem](HIDDEN_SPARSE_PROFILE_SVP.md) permits separated active lags and an exponentially large cyclic-sublattice index. It recovers an anchor by twisting the given metric and invoking the repository's rank-one trace bound, then applies the denominator energy inequality to obtain the complete shortest shell. It uses a different hypothesis and supplies no arbitrary-target CVP guarantee at exponential index.
