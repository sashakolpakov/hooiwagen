# Independent audit of half-rate conjugate switches

Audit date: 2026-12-05. This is an unpublished research audit.

The strongest current hidden-input theorem is now [HIDDEN_SIGNED_IDEAL_SVP.md](HIDDEN_SIGNED_IDEAL_SVP.md), independently checked in [HIDDEN_FIBER_ACQUISITION_AUDIT.md](HIDDEN_FIBER_ACQUISITION_AUDIT.md). For fixed numbers of lower prime pairs and polynomial-size split primes, logarithmic lower-field degree suffices for quantum exp(O(log² n)) exact SVP and complete shortest-shell recovery. The chart comes from a reference ideal and the existing prescribed-value algorithm. It needs no class presentation. Thus the former degree exponent above one third is no longer the applicable bound for this half-rate family. All minima are reported in the supplied metric; an unspecified prime and metric scale do not determine an unscaled numerical minimum uniquely.

The independent replay `python3 -B experiments/half_rate_fiber_flips.py` passed at degree 4096, lower degree 512, and prime 40961. It took 1.93 seconds including compilation. Across all 256 switch masks, the squared minima were:

| Squared minimum | Number of masks |
| --- | ---: |
| \(p\) | 1 |
| \(3p\) | 30 |
| \(4p\) | 26 |
| \(5p\) | 199 |

It examined 1,638,480 nonintegral block rotation classes, obtaining the exact gap \(56179565534/1677803521>33\). The integral enumeration counted 846 signed ternaries and 2,233,220 signed quaternaries. Together with the exclusion argument for other words below energy five, these certify exact minima. All 256 original evaluation sets were checked by NTT using 30 distinct winning Jacobi products. All 255 nonempty masks passed the indecomposability height condition. This is a classical arithmetic certificate, not a quantum execution. [Replay](../code/experiments/half_rate_fiber_flips.py)

The hidden-input class-relation step now has a direct Hermitian alternative in [DYADIC_WITTPIC_CLASS_STATES.md](DYADIC_WITTPIC_CLASS_STATES.md). The independent first-principles audit checks uniform bit bounds, positive amplitudes, exactly \(2n\) preimages per good Hermitian Gram, coherent erasure, and the finite abelian hidden subgroup reduction. This avoids the specified-prime oracle entirely. The separate [specified-prime relation derivation](DYADIC_SPECIFIED_PRIME_RELATIONS.md) now includes an independent repair of the cited oracle theorem's incompatible separation parameters. Its polynomial complexity still uses the published finite-precision state-preparation circuit; explicit gate exponents for the finer mesh have not been rederived. Neither dependency affects the explicit-check classical theorem or this replay.

The internal argument of [HALF_RATE_CONJUGATE_SWITCHES.md](HALF_RATE_CONJUGATE_SWITCHES.md) checks. Its explicit-check theorem is deterministic classical: at a polynomial-size split prime, independent switches above a fixed number of lower prime pairs with degree \(m\ge n^\epsilon\), fixed \(\epsilon>0\), permit exact Euclidean SVP and fixed normalized-energy shell listing in polynomial time. The earlier class-relation method uses \(\epsilon>1/3\); the reference-ideal method above supersedes that restriction for the half-rate family. The class-relation constructions remain separate results. No published files were changed.

Checking one root from each inverse pair gives a Euclidean self-dual negacyclic code, by Fourier inversion and the half-dimensional evaluation space. The Jacobi generator has \(a\bar a=p\), so its multiplication scales squared lengths by \(p\). The corrected ideal \(U\) has \(U\bar U=R\). A raw Gram therefore has content exactly \(p\), since \(G/p\) is integral unimodular; its normalization need not be supplied separately.

For one fiber, the allowed correction is \(v_i=s_i b_i\), with \(b_i\in\{0,1\}\). Replace \(b_i\) by \(1-b_i\) at negative signs and shift the class target by the known negative-charge sum to reduce to the binary formulation. The general interval fold also checks: after recovering \(\delta=u_i-u_{i+d}\), subtract \(\delta G_i\) and replace the interval by \(I_1\cap(I_0-\delta)\).

## Common anchor and complete enumeration

Mixed signs require vanishing on **both** lower fibers. The note correctly uses \(\prod_j(\mathfrak p_j\bar{\mathfrak p}_j)^A\), of index \(\prod_jp_j^{2A}\). A collision of weight-\(k\) lower words gives an integral \(f\) in every admissible \(U\), with coefficient energy and absolute coefficient sum at most \(2k\). Every bounded-energy candidate satisfies \(x\bar f\in R\), so a constant-radius coefficient ball and exact division enumerate the complete shell, rather than just returning an anchor upper bound.

The averaged-anchor improvement checks independently. Of \(N\ge2M\) constant-weight words, equal-residue disjoint pairing gives at least \(N/4\) anchors. Their covariance bounds the total centered squared image norm by \(Nkq_0(x)\); squared pair differences cost at most twice this sum. Some anchor therefore satisfies \(q_0(x\bar f)\le8kq_0(x)\). Trying all anchors and the common ball yields the stated \(n^{O(k+kD)}\) bound. This part uses no quantum subroutine.

## Hidden classes and indecomposability

For \(B\) disjoint fibers the denominator logarithm of a nonzero relation is \((e/d)\sum_{j,i}|z_{j,i}|\log p_j\). The height bound and Cauchy–Schwarz give \(\operatorname{nd}_{\min}\ge cn/(e\sqrt B W)\). The displayed radius condition correctly places every admissible difference inside Galactic Theorem B(a)'s radius. At \(\gamma>2\) the list is unique. The interval updates, terminal tuple search and norm-prescribed chart verification are consistent.

For the top conductor involution, \(s_{i+e/2}=-s_i\), so \((\sigma v-v)_i=-s_i(b_i+b_{i+e/2})\). Every nonempty pattern gives a nonzero ideal quotient of denominator at most \(p^{2e}\). The height inequality excludes principality. An ordinary orthogonal decomposition would give an integral isometry anticommuting with the marked root, forcing equality of these classes. This proves the nonempty-pattern indecomposability claim. Distinct masks likewise have distinct classes. The odd-denominator refinement permits \(c=\log(1.23)\), improving constants without changing the exponent threshold.
