# Preparing a tower child from scalar multiples of one affordable word

At one projective digit let the residue field be k=F_(3^f), with dyadic f≥2, and let d=f/2. The scalar rotation η has order 8d. Its d-th power generates F9*, and 1,η,…,η^(d−1) form a basis over F9. The scalar lifts of η and F9* act by isometries on the original module. For two independent k-linear readings with values (u,v), form the columns

    z_i = (Tr_(k/9)(η^i u), Tr_(k/9)(η^i v)),   0≤i<d.

The trace basis inverts this array. Every nonzero multiple of a nonzero pair selects the same homogeneous child. A zero pair already belongs to each named reading kernel. At a later digit on the parent u₀≡λv₀ mod π^e, use the residue readings (u₀−λv₀)/π^e mod π and v₀ mod π on its restricted module. They still commute with scalar multiplication. Thus the alphabet stays at 81 on each such digit. [Rotation costs and digit preparation](ROTATION_TRACE_ENERGY.md)

## Counting the preserving arrays

Choose j distinct basis positions uniformly, and independent uniform eighth roots t_i there. The scalar a=Σt_iη^i has one of N_j=binom(d,j)8^j distinct nonzero reductions. For an affordable x with nonzero measured pair, the N_j arrays of ax all differ. All k-linear readings acquire the same scalar, so their F9-linear dependencies and the span of the columns stay fixed.

At least N_j/324 of the proxy words satisfy q(ax)≤j q(x). Condition on the support and on each root modulo sign. The remaining independent signs give q(ax)=j q(x)+W, with W a centered degree-two polynomial. The degree-two Bonami inequality gives ‖W‖₄≤3‖W‖₂. Interpolation then gives E|W|≥‖W‖₂/9. Since E W₋=E|W|/2, Cauchy–Schwarz gives Pr(W≤0)≥1/324 unless W is identically zero, in which case all signs pass. This bound holds for nonhomogeneous centered polynomials of degree at most two as well.

Suppose U bounds the total projected array cost through physical cap B by a quadratic comparison. The fraction just counted passes jU by the same comparison at jB. The result also holds given only the actual sum of the squared-norm bin minima at x. Choose a lift attaining the minimum at each trit reading. To add signed rotations, permute this whole list of lifts, apply the signs, and add. Each resulting lift is in the required additive bin. The sum of its squared norms has conditional mean j times the original array cost and the same centered quadratic remainder. For two controls projected from a larger symbol, retain a minimizing joint symbol for each original position when forming the sums. This argument requires the additive reading maps and the squared-norm prices.

Write Z(jU) for the input counter's number of arrays on the specified span at the enlarged cap, allowing outer rounding. A uniform initial state on them reaches a preserving child with probability at least N_j/(324 Z(jU)). At cap j₀U sum N_j/324 over 1≤j≤j₀, since the scalar sets are disjoint. The input selects the cap and computes the denominator. This can certify overlap even when Z is exponential. The proxy words serve to name the original word's child.

## A direct product preparation

Each column is zero or belongs to one of the ten projective lines of F9². Its type τ records the eleven multiplicities. Enumerate the at most (d+1)^10 types consistent with the input span and the rotation-invariant projected cost. Given a type and j, draw j positions from the type without replacement, apply an independent uniform eighth-root multiplier to each symbol, and add in F9². Write P_(τ,j) for the resulting law. A dynamic program computes its integer numerators with 81(j+1) entries per layer and denominator N_j. A selected zero symbol admits all eight scalar choices.

Every column of the array of ax has this marginal. Multiplication by powers of η cyclically shifts the columns and multiplies wrapped entries by elements of F9*. The independent scalar coefficients absorb these factors and all original orientations. Thus the type suffices even though the actual output columns can be correlated.

Prepare d independent copies of P_(τ,j), invert the trace coordinates and compute the child. For the true type and a nonzero pair the mass on that child is at least

    N_j exp(−d H(P_(τ,j))).

Here H uses natural logarithms. Sum the source probabilities of the N_j distinct arrays. By the marginal identity their geometric mean is exp(d Σ_y P(y)log P(y)). The arithmetic mean gives the bound. The all-zero pair can take any fallback. Mix uniformly over all retained types and j before a winning child is known, losing at most d(d+1)^10. Integer ranks in the finite distributions give a sampler. A coherent implementation with trace-distance error ε decreases the probability bound by at most ε.

For a single input-selected product law Q the lower bound for each type is N_j exp(d Σ P log Q). At fixed j the best worst-type exponent is −d H(Q*), where Q* maximizes entropy over the convex hull of the retained marginals. On their joint support Q* is positive. First-order optimality gives ΣP log Q*≥ΣQ* log Q* for every P in the hull. Conversely test any proposed Q at Q* and use nonnegative relative entropy. A rational proposed Q can be certified by checking the finitely many marginals with outward-rounded logarithms. The type mixture above avoids this optimization.

Alternatively take Q(y)=exp(−β c(y))/Z₁ for the projected symbol cost c and β≥0. The additive lift argument bounds the expected total cost of weight-j multiples by jU. Jensen's inequality and disjointness of the scalar sets give a total overlap at least

    ((1+8 exp(−β U))^d−1)/Z₁^d .

Use the attainable alphabet when any symbol has infinite cost, and take a uniform law there for β=0. Conditioning the product state on the specified span by the weighted span counter improves the denominator because all these proxy arrays pass.

## A blind correlated state at large precision

There is also a preparation that needs no proposed type or one-column marginal, even when the symbol alphabet consists of high-precision local values. Write K for the finite alphabet size and m for the number of positions. Choose c uniformly in 1,…,min(m,K), choose a uniform c-element dictionary, choose uniform positive counts summing to m in sorted dictionary order, then draw a uniform shuffle of those counts. Each of the four choices supports integer ranking and unranking in polynomial time in m and log K, using binary search on binomial coefficients for the dictionary. The emitted array recovers its dictionary, counts, and shuffle rank, so all choice registers can be erased. This assumes a public indexing of the symbol alphabet.

For any unknown product law Q and any tuple y using c distinct symbols, the correlated source assigns it probability at least

    Q^m(y) / [min(m,K) binom(K,c) binom(m−1,c−1)] .

Indeed, the last conditional probability is the inverse multinomial coefficient; multiplying that coefficient by Q^m(y) gives a probability of a count vector and hence at most one. For a uniform scalar-proxy law U_j with N_j distinct tuples and common marginal P, the relative entropy to this blind source is consequently at most

    m H(P) − log N_j + log min(m,K) + E[c] log(mK).

Here E[c]≤Σ_s min(1,mP(s)) follows by the union bound and needs no independence. A small alphabet supplies a worst-case bound before seeing any type. At larger precision a bound on the effective alphabet or entropy is a substantive input to an overlap certificate. It does not affect the cost of preparing the candidate state.

This also works on consecutive blocks of w columns for w dividing d. The coefficient-support law is invariant under a↦η^i a, including the twist when an index wraps, so all m=d/w aligned blocks have the same joint marginal. Use their ordered w-tuples as the symbols of an alphabet of size K^w. The resulting entropy term is (d/w) H(P_block)−log N_j and can be smaller than d H(P_column)−log N_j. The dictionary penalty must use the block alphabet. Trying all dyadic w costs only one additional choice of log₂(d)+1 possibilities. A low-complexity full-precision proxy law can therefore be used without enumerating its full-precision type.

## Absolute affine targets and the original field line

Let F=Q(η) have degree 4d with basis 1,η,…,η^(d−1) over Q(ζ₈). For an exact F-linear target map h and h(x)≠0, the N_j absolute targets h(ax)=a h(x) are distinct in the number field. A state uniform on an input-priced outer set of Z′ targets for words through jB therefore names one of at least N_j/324 qualifying proxy targets. If h(x)=0, price its known kernel separately. Other conductor degrees can use the argument with their available root alphabet and powers independent over its coefficient field.

For a named target return every physical lift through the proxy cap, or use a decoder with a verified uniqueness radius there. For each returned nonzero y saturate Fy in the **original** integral lattice L and price its original-metric shortest vector. A returned y=ax yields the line through x. Choosing an arbitrary cheapest lift on the enlarged affine target only suffices when it gives that line. If the homogeneous kernel has squared minimum greater than 4jB, at most one lift can occur. Squared minimum at least 2jB bounds the list by 2(s+1) for real kernel rank s. Append a nonnegative coordinate to lift the displacements in their affine ball to a sphere of radius √(jB); their pairwise distances are at least √(2jB), hence their lifted inner products are nonpositive. Such a code in dimension s+1 has at most 2(s+1) members. Finding the lifts, proving emptiness and pricing their original lines require actual subroutines. [Affine conductor prices](RELATIVE_AFFINE_CHILDREN.md)

The product-state estimate survives this physical energy requirement. Let U_j be uniform on the N_j distinct proxy keys, P the prepared key distribution, and D its relative entropy D(U_j‖P). For a product state this is the sum of the marginal cross entropies minus log N_j, even when the proxy coordinates are highly dependent. In particular the matched product above gives D=d H(P_(τ,j))−log N_j. Let E be the subset whose physical proxies pass the enlarged cap, with U_j(E)=δ≥1/324. Data processing on the single event E gives

    D ≥ δ log(1/P(E)) − H_binary(δ).

Consequently P(E)≥exp(−324(D+log 2)). Thus a certified polylogarithmic cross-entropy deficit still suffices after the proxy cap is enforced. This requires a source on the actual decodable keys. In particular, cheap first-digit marginals alone do not supply a source on a full absolute key.

There is a paid full-coordinate case. In a rank-one ambient K-module with an invariant metric, read the **whole absolute residue class** modulo π^t L, at the place with |π|²=3 at every complex embedding. The signed rotation orbit spans rationally, so the rank-one lattice is semistable and its minimum root covolume equals its root covolume. Choose t so that the root covolume of π^t L exceeds 3√(jB). The published fixed-rank bounded-distance algorithm with γ=3 decodes a named class containing a point through jB. Verify the result in the original metric and class. Its squared minimum exceeds 9jB, so the class contains at most one such point. In fact all N_j proxy keys are distinct when the chosen lower-field basis retains its F9 independence at the residue place. The nonzero original x survives modulo π^t L by the energy bound, and a−a′ is a local unit for distinct multipliers. When a lies in a proper lower field F, the decoded nonzero y=ax determines exactly Fy=Fx. No recovery of a is required. The readout still needs an input-priced state on the full class tuple at this precision, and the work on the saturated F-line is a separate child call. [Physical decoding and fixed-rank theorem](ORBIT_INVARIANT_WINDOW_READOUT.md)

A fixed nonzero affine node x∈x₀+Λ permits centered proxies y=x₀+a(x−x₀) when x₀ is a known integral offset and Λ is stable under the chosen scalar order. The target is h(x₀)+a(h(x)−h(x₀)). The Rademacher polynomial also has a linear term, with conditional mean q(x₀)+j q(x−x₀). The same fraction passes T=q(x₀)+jV for any verified V≥q(x−x₀), for example (√q(x₀)+√B)². When h(x)=h(x₀), price that named fiber separately. Recovering a qualifying proxy otherwise gives x₀+F(y−x₀), to intersect with the original affine lattice and price there. A large offset can make T expensive. A solver that scales the whole center instead must represent those changed affine classes and charge the corresponding orbit. Arbitrary extra predicates on the original affine node need an independent preservation test.

If two independent absolute target maps h₁,h₂ are priced on the **same** centered proxy, their joint nonzero reading (s₁,s₂)=(a h₁(x−x₀),a h₂(x−x₀)) supplies the covector s₂h₁−s₁h₂ directly. Its translated kernel gives the target line in field rank two and a hyperplane in higher rank. This conclusion uses exact readings in F. A finite projective label alone gives the local child.

## Finite check and scope

Over F81=F9[η] with η² generating F9*, use two relative trace columns and cap 12 from the coupled trit metric x²+xy+y². Three full-span types pass, giving six input-selected product laws. An independent traversal of all non-base-field slopes found 24 affordable directions and checked 768 affordable-array and scalar-weight pairs. Every column marginal and geometric-mean inequality was checked in integer arithmetic. The blind mixture puts mass 13/768 on each affordable direction. A uniform two-column array puts 80/6561 on each such direction. This tests the finite source arithmetic. [Exact replay](../code/experiments/scalar_multiple_array_state.py)

Both preparations tolerate exponentially many proxies. An end-to-end quasipolynomial guarantee still requires sufficient overlap and affordable original child prices on a complete tower path. The number of input types and the scalar symmetry alone do not establish these conditions on arbitrary dense native instances.
