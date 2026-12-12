# Acquiring a common span for low-motion permutation strides

Fix the native congruence at the original split prime \(p\). A written permutation profile assigns a multiset of normalized integer digits to each site group. The signed site labels are \(r_i=\epsilon_i\omega^i\in\mathbb F_p\), and the target is \(\sum_i r_i z_i=s\). Remove constant groups and select one reference site \(b_g\) in each remaining group. Put

\[
 d_i=r_i-r_{b_g},\qquad s'=s-\sum_g r_{b_g}\sum_{i\in g}z_i
\]

with the removed groups' contributions also subtracted from \(s'\). The group sums are written in the profile. Discard the reference coordinates, which have \(d_i=0\). All remaining \(m\) differences are nonzero. The full vector \(z\) still denotes original normalized digits, with the reference digits implicit from the group sums. [Earlier phase sweep with a written stride](PERMUTATION_PHASE_SWEEP.md)

## Long windows imply a small simultaneous lift

Suppose an unknown nonzero stride \(d\) supports an \(N\)-term progression of multipliers, \(2\le N\le p\), with at most \(W\) coefficient wrap events as in the phase sweep. The origin and per-group phase offsets may both be unknown. At a site \(i\), write the lifted stride with these offsets as \(v_i\), and let \(W_i\) be its number of wrap events. The difference of the two endpoint phases in \([0,p-1]\) gives \((N-1)|v_i|<p(W_i+1)\). Thus the anchored stride vector

\[
        a(d)_i=\operatorname{ctr}_p(d d_i)
\]

satisfies \((N-1)|a(d)_i|<p(W_i+W_{b_g}+2)\le p(W+2)\). Consequently all such strides, with whatever origins and offsets, occur inside the attained box

\[
 S_H=\Lambda\cap[-H,H]^m,\qquad
 \Lambda=\{a\in\mathbb Z^m:a\bmod p\in\mathbb F_p(d_i)_i\},\qquad
 H=\min\left(\left\lfloor\frac p2\right\rfloor,\left\lfloor\frac{p(W+2)}{N-1}\right\rfloor\right).
\]

The zero vector represents stride zero alone. In particular, an exact proof that \(S_H=\{0\}\) excludes every such progression of the prescribed length and cost on this profile. The box can admit extra strides, which remain legitimate multipliers for the original native check.

Conversely, a nonzero attained stride with \(H<p/4\) supplies an explicit zero-crossing progression. Restore the zero coordinate at each reference site and put \(m_g=\min_{i\in g} a(d)_i\). The group offset \(\gamma_g=r_{b_g}+d^{-1}m_g\) makes each effective stride equal to the ordinary integer \(a(d)_i-m_g\in[0,2H]\). At multipliers \(j d\), \(1\le j\le\lfloor(p-1)/(2H)\rfloor\), the site phases are exactly \(j(a(d)_i-m_g)\) with no wrap. This acquires an origin and offsets from any short stride, and matches the zero-crossing necessary length bound to an absolute constant factor. Different strides can supply different group offsets. All their multiplier arms can be priced together in the span construction below with \(t_0=0\).

## Learn the attained rational span one site at a time

Any \(k\times k\) minor of attained rows is divisible by \(p^{k-1}\). Indeed after selecting a row with a nonzero reduction in the residue line, subtract an appropriate integer multiple of it from every other row. If every selected row already vanishes modulo \(p\), the divisibility is even stronger. Hadamard bounds its magnitude by \(k^{k/2}H^k\). Hence

\[
                     k^{k/2}H^k<p^{k-1}
\]

implies rank at most \(k-1\), for every prefix as well as for the full attained box. One can test the strict inequality on squared integers. For instance, at polynomial-bit height, \(N\ge p^\eta\), \(W=p^{o(1)}\) and \(\log n=o(\log p)\), one can use \(k=O(1/\eta)\) when \(\eta\) is fixed.

For a prefix, compute its current attained rational span \(V\), keeping genuine box vectors as a spanning basis. On appending a coordinate every attainable new view belongs to \(V\times\mathbb Q\). Intersect this auxiliary space with the **original** prefix lattice by integer kernel and HNF. In detail, a basis of the prefix lattice comes from a unit first-coordinate pivot on the written residue line and \(p\) times all remaining coordinate axes. Pull the rational span equations back through that basis and take the saturated integer kernel. The resulting lattice has dimension at most \(k\). The physical box now consists of ordinary linear inequalities in those lattice coordinates. Recover an attained basis by iterating fixed-dimensional integer feasibility outside the current span. Each independent integer form vanishing on the current span contributes at most two feasibility tests, for its value at least one and at most minus one. Every success increases rank. This prices all failed queries with \(O(mk^2)\) calls in dimension at most \(k\), polynomial bit size, and a fixed-dimensional integer-programming factor. A trivial dimension cap applies when no sharper \(k\) is available.

The construction gives the entire actual span, not just an upper bound or a list of generators of the modular line. Nonzero basis vectors directly give valid strides by reading any one residue pivot. No enumeration of the prime, the possibly huge set of strides, or the huge progression parameter is needed.

## Price all these strides at one written origin

Let \(V=\operatorname{span} S_H\) have dimension \(r\). For any admissible stride and index \(j\), \(u=j a(d)\) lies in

\[
                V\cap\Lambda\cap[-p(W+2),p(W+2)]^m .
\]

Use this entire lattice box. At a written origin \(t_0\), assign the actual multiplier \(t=t_0+u_i/d_i\bmod p\) using any pivot. All other coordinates have the same normalized modular ratio. There is no need to ask whether \(u\) has an integer factorization as \(j a(d)\), since every extra vector still makes a genuine phase of the same profile. Use the raw phase at site \(i\) equal to the remainder of \(t_0d_i+u_i\) modulo \(p\). A reference site has phase zero before circular cuts.

The coordinate wrap hyperplanes on \(V\) number \(O(m(1+W))\). Refine this arrangement by group order and adjacent-gap comparisons inside each cell. Try all circular cuts as in the written-stride sweep. On a cell each endpoint and gap order is fixed, with their scores affine in \(u\). Enforce \(t\ne0\), and impose a close-gap aperture by one integer target-wrap variable. Specifically, use the affine lift \((t_0+\nu u_i)s'\) with \(\nu\) a written inverse of \(d_i\bmod p\). Its slack from the endpoint plus an integer multiple of \(p\) must be in the half-open gap interval. Both this condition and an optional candidate-word slack test are linear. The additional target variable has polynomial bit bounds from the box and the written raw coefficients. The zero phase is excluded by the at most two ordinary positive/negative residue branches at the pivot, or by removing the zero-phase faces, which are among the wrap hyperplanes for that pivot. Fixed-dimensional integer feasibility then names an actual multiplier if the aperture, or a physically verified candidate, is attained.

The number of operations per written origin is bounded by \((n(1+W))^{O(r+1)}\prod_g(1+|I_g|)\), the fixed-dimensional integer-programming factor, and the charged sparse endpoint lists. This covers every sufficiently long low-motion stride at that origin jointly. An arbitrary unknown origin is not included in this phase sweep. The following profile cut applies even when the origin is unknown.

## Origin-free affine cuts and an original short witness

Every attained nonzero stride row \(a\) gives the exact ordinary condition

\[
              a\cdot z=b\quad\text{for some } b\equiv d s'\pmod p .
\]

Compute the exact minimum and maximum of \(a\cdot z\) by rearrangement in each prescribed group, with reference coefficient zero. List just the values in that interval congruent to \(d s'\). For maximum normalized absolute sum \(L\), the interval has width at most \(2LH\), so there is at most one value when \(2LH<p\). The exact two extrema can give the same conclusion even if this sufficient bound fails. No value rules the whole profile out. Using a basis of the learned span gives independent affine constraints in the free coordinates. Under uniqueness they cut the entire profile by the known rank, independently of the unknown phase origin. With several values keep the exact union of corresponding affine slices. When bounded reading ranges are affordable, an additive grade transfer on these rows prices all native assignments on the profile, with original physical guards checked or included. One nonzero row and its whole wrap list express the original congruence exactly.

There is also a direct way to turn a sufficiently short attained row into an original native word, independent of whether the profile itself contains a minimum. Choose \(m_0\) reference differences. They are independent as original coefficient vectors: each free site's coordinate singles out its difference. For integers \(C\ge1\) with

\[
                (C+1)^{m_0}>2m_0 C H+1,
\]

two vectors in \([0,C]^{m_0}\) have the same integral reading against the selected coordinates of \(a\). Their difference gives a nonzero original native word. The squared energy is at most \((m_0^2+m_0)C^2\), accounting for the squared sums added back at the reference sites. For \(m_0\) polylogarithmic, an exact integer-box kernel search or original induced SVP in these coordinates recovers one at quasipolynomial cost. In particular, if the stated energy bound is through the trial cap, there is a verified original witness even when no near-endpoint inequalities occur.

## Generic restriction on the long-window route

Fix \(0<\eta<1\). For all but \(2^{(1-\eta/3+o(1))n/4}\) primes in \([2^{n/4},2^{n/4+1}]\), **no** profile with at least a sufficiently large constant \(m_0=m_0(\eta)\) active reference differences has a progression of length at least \(p^\eta\) and wrap budget \(2^{\operatorname{polylog} n}\). This ranges simultaneously over all primitive roots, profiles, group offsets, strides and origins. To prove it, use \(H\le 2^{(1-\eta+o(1))n/4}\) and choose \(C=\lceil(4m_0(H+1))^{1/(m_0-1)}\rceil\). The previous collision would yield a nonzero physical polynomial supported on \(m_0\) signed reference differences, with each multiplier bounded by \(C\). There are at most \((2n)^{2m_0}(2C+1)^{m_0}\) possible words before any choice of prime or root. They are nonzero elements of \(\mathbb Z[X]/(X^n+1)\), since \(n\) is dyadic and each word is a nonzero physical vector of degree less than \(n\). Each prime at which they vanish at a primitive root divides their nonzero algebraic norm. Each norm has log size \(O(n\log(2m_0 C))\), so it contributes only polynomially many hard-interval primes. Taking \(m_0>3/\eta+1\) proves the stated estimate. This restriction concerns long low-motion progressions and leaves short multiplier menus, the actual permutation solution set, and other prime-dependent cuts unrestricted.

Every active group has at least two sites. A profile with fewer than \(m_0\) reference differences therefore has fewer than \(2m_0\) genuinely varying sites. All permutations of such a profile already fit a literal constant-size list for fixed \(\eta\). Thus on the primes outside the exceptional set, a progression whose length is a fixed power of \(p\) and whose event budget is quasipolynomial cannot compress a large permutation profile by this method.

The same count gives a subexponential version. Write \(L=(n/4)\log 2\), require length at least \(e^s\) and \(W+2\le e^{s/4}\), with \(C_0\sqrt{L\log n}\le s\le L\) for a large absolute \(C_0\). Take \(m_0=\lceil 16L/s\rceil+1\). The log of the number of potential exceptional primes in the previous proof is at most

\[
          L-3s/4+O(1)+\frac{L}{m_0-1}+O(m_0\log n) < L-s/2 .
\]

So outside that exceptional set, even this shorter progression requires only \(O(L/s)\) varying sites. The literal search at the bottom of this range is subexponential, and the result does not provide quasipolynomial coverage there.

## Exact input checks

The replay uses exact linear integer feasibility in the learned lattice coordinates. It first checks 30 independent random small boxes against numerical enumeration used solely for verification.

- For \(n=16,p=47809,\omega=3069\), use the earlier diagnostic LLL guide and its 15,120-word profile at grade eight. At \(H=\lfloor p/16\rfloor\), the attained box is zero: 18 calls in dimension at most four, stopping after eight of 13 reference differences. This excludes every zero-crossing progression of length at least 34 on that profile, for all origins and offsets. A separate wider box \(H=\lfloor p/4\rfloor\) recovers rank two with 74 calls in dimension at most 11. One computed stride admits precisely two raw lifts in the rearrangement range. The per-group score transfer uses 313 distinct additive states and recovers both grade-eight words in the profile. An independent original-ball enumeration verifies the two words and 32 minima in the whole first shell. The guide and profile were selected for the earlier diagnostic; the integer solves and score join receive neither a minimum nor a stride.
- For the constructed large-height control \(p=44^{16}+1\), three integer feasibility calls in dimensions at most two discover the rank-one span. It gives one exact raw lift and returns both minima in the profile. Sweep the primitive lattice line in the entire box with \(W=0\) and written origin zero. A total of 17,542,452,179,917,953,176,093,036 nonzero signed control parameters reduce to 57 gap cells, 114 pairs of floor sums and 16 candidate prime checks, recovering both minima at positive slack. This control exercises symbolic processing of the full learned span at large numerical height.

[Exact replay](../code/experiments/permutation_stride_span.py)
