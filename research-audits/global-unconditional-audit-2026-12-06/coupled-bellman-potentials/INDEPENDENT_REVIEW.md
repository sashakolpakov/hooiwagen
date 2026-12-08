# Independent review of the sealed Bellman experiment

The single frozen run and independent verifier passed. The mathematical
outcome is **UNKNOWN**, with an improved original-coordinate incumbent of
45. No minimum or exclusion through energy 44 was proved.

The preparation uses only the original G,J and previously certified basis U.
All 20,864 fixed signed proposals were checked; proposal 499, U column 8
minus column 22 (zero-based), improved 48 to 45. The independent checker
reconstructed every proposal, the original three-square metric, all eight
geometric recurrence trials, the reduced modulo-8 recurrence, and the actual
energy grid 1. The resulting threshold is 44.

The independent C++ implementation derives each transition by minimizing the
two integer squares over the required y congruence. It evaluates parabola
envelopes by rational crossing comparisons, separately from the producer's
integer-ceiling method. All four complete potential arrays were compared,
covering 19,922,944 state values. The eligible set has 1,333,742 states, and
the four minimum potential increments are 2, 11, 16, 16. Every proposed
strict exclusion test therefore fails.

A separate posthoc consequence of the already verified arrays is
**28 <= minimum <= 45**. Their global minima are 2, 44, 76, 110. For a
genuine anchored closed word of energy q<=44, the same path gives
h_k(u)<=q+h_(k-1)(u), hence h_k(u)<=kq. Therefore
q>=max_k ceil(min(h_k)/k)=28. The excluded x=0 nonzero branch has energy at
least 128, and all words above the threshold have integer energy at least
45, so they also satisfy this lower bound. This inference requires no new
scan or run and does not change the frozen algorithm's UNKNOWN status.

The nonconstant-terminal Q4 control checked 20,000 explicit paths, including
250 closed paths. The envelope controls checked 604 direct values. All three
artifact corruptions were rejected. The proof checks terminal negation in
both the residue and previous-coordinate state; a free-boundary optimum is
never identified with a closed word.

Read-only postreview recomputed all 17 sealed source/input hashes and checked
the independent report's result and freeze bindings. No producer, verifier,
compiler or earlier main was rerun during this postreview. The single-run
wrapper took 16.775362208 seconds, including 2.808535500 seconds of compilation,
a 6.113631584-second worker process, and a 7.640905208-second checker process.
These nested process measurements must not be added again to their enclosing
wrapper. Input copy/seal and inherited preparation are separately recorded
by the producer; the old worker envelope already contains its old metric
preparation.

Result SHA256:
`3e86356a7a154f83bceccab94fd8966c1d0168b9131ee06b81b9392cbbf79d28`.

Freeze SHA256:
`26e0198a4c4f57edc34e1cc10905a5507586032d60eee5c3326bfe61cb77fb6e`.

The reusable operation costs O(number_of_passes * n * Q^D * P), with the
numeric residue-state factor Q^D charged explicitly. Neither this complexity
nor the successful exact replay supplies an unrestricted quasipolynomial
SVP bound. Frozen sources, arrays and earlier UNKNOWN outcomes are unchanged.
