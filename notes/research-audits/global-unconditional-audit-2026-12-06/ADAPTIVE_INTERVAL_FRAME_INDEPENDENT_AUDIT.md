# Independent audit of adaptive interval-frame degree

Full-text review of [ADAPTIVE_INTERVAL_FRAME_DEGREE.md](ADAPTIVE_INTERVAL_FRAME_DEGREE.md): **PASS**. The refinement improves a proved asymptotic degree bound while retaining the uniform theorem as a fallback. It makes no minimum-readout or empirical improvement claim. This audit used mathematical derivation and source-text reads only; no experiment, executable import, compilation, candidate arithmetic or frozen-file edit was performed.

## Nearest-plane generation and bit cost

Descending exact nearest-plane in the full rational Gram--Schmidt basis leaves coefficients of magnitude at most one half in that orthogonal basis. Hence its residual squared norm is at most one quarter of the sum of Gram--Schmidt squared lengths, which is at most `N/4` times the largest original row squared norm. No reduced-basis hypothesis is necessary.

Every chosen lattice correction has integral D-coordinates. Thus `R=I-KD` is integral and `I=KD+R` certifies full-dual generation exactly. This retains the N independent rows of D and at most N nonzero residuals, without enumerating the numerical index of D. The saved bound

    sqrt(B) max_j ||a_j|| <= 121 N^3 max(1,sqrt(N)/2)

follows from the already audited primal approximation, dual approximation and length-unit transference. For N>=4 this is `(121/2)N^(7/2)`.

Gram--Schmidt denominators are bounded by minors of the rational Gram matrix; nearest-plane uses those fixed rational data for only N descending steps per target. The coefficient magnitudes can be large, but their bit lengths grow polynomially in dimension and input/output height. Exact rational arithmetic and rounding therefore preserve the claimed bit complexity. I also checked the cited antecedents: [NATIVE_DUAL_SHELL_RESIDUAL.md](../../NATIVE_DUAL_SHELL_RESIDUAL.md) already uses the orbit residual bound, and [CONDUCTOR_TARGET_FLAGS.md](../../CONDUCTOR_TARGET_FLAGS.md) states the general Gram--Schmidt residual estimate.

## Adaptive widths and strict gate

Taking `m_j=max(1,ceil(sqrt(B nu_j)))` is an exact integer-square-root and rational-comparison operation. The ceiling adds at most one to the real width bound, which does not change the stated asymptotic degree. All translates of a row have the same dual norm, so a shared width on each orbit is valid.

Because every `d_j=2m_j+1>=3`, the interval bound is at most `1/12`. A positive s with `Mn<12^(2s)` therefore exists with `s=O(log(Mn+1))`. The refined rational sum can only reduce this choice. Equality is correctly rejected. Testing at most logarithmically many successive s has polynomial rational bit cost: each denominator exponent is O(s), and the common-denominator length is bounded by the sum of the written lengths, not the numerical product of denominators.

Even powers preserve nonnegativity and the real zero set, integer values on original words, and exact cyclic invariance. The saved proof correctly establishes cap equivalence with the original lattice. It does not claim equality with the older uniform zero set outside that cap. Zero remains and must be excluded by any SVP readout.

## Radical ideal and representation

Keeping the N independent equations unpowered gives a product of copies of Q indexed by a rectangular grid. On each rational factor, the even-power sum vanishes exactly when every residual vanishes. Thus adjoining that sum deletes precisely the same factors as adjoining all unpowered residuals. The resulting N+1-generator ideal is radical and split. Powering the independent equations instead would not justify that claim; the note explicitly avoids doing so. Nonsingularity of the designated D is an exact check when accepting this algebraic presentation.

The degree bound is `2s max_j d_j=O(N^(7/2) log(N+1))`. The direct circuit cost `O(n sum_j[N+m_j+log(s+1)])` includes dense measurements, interval products and binary exponentiation. The factorial and powered-denominator bit bounds are correct. These costs are polynomial in dimension, numerical widths, power and written heights, so postprocessing preserves the inherited quasipolynomial degree dependence and fixed polynomial original-height dependence.

Finally, choosing independently between two verified integral residuals for each original generator preserves an integral K and full generation. This optional comparison and the unchanged uniform fallback are sound. The refinement supplies no additional bound on selecting the least-energy point of the acquired finite locus.
