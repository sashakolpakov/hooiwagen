# Independent post-run review

The single sealed run and its independent checker both passed. This
post-review recomputed all 13 frozen source/input hashes, all 10 initial
inventory entries and all 16 final inventory entries. It bound each
case to the frozen original input and aggregate, checked the independent
case/result hashes and duplicated process records, and directly evaluated
the four saved original-coordinate incumbent energies. No producer,
checker, old executable, reference enumeration or field calculation was
rerun. All sealed sources and results remain unchanged.

| Input | Result | Divided norm score | Certified minimum / upper bound |
|---|---|---|---|
| m=2 | EXACT | 4/9 | minimum 2^65 |
| m=4 | EXACT | 64/81 | minimum 2^65 |
| m=8 | UNKNOWN | 16384/6561 | upper bound 2^65 |
| valid metric mismatch | UNKNOWN | not tested | upper bound 2^65+1 |

For each recognized input the producer exhausted all 41 subsets of sizes
one through three, including all 20 triples. It acquired eight divisible
triples and four complementary partitions. Tensoring the two selected
divided norms supplies the squared scaling 1/4. The calibration proves
dyadic valuation exactly two; the Gaussian binary coefficient restriction
is primitive, so this is a value divisor beyond coefficient content.

The saved independent checker used 306 recursive quadratic norms,
including every actual representative in the 16-point second-layer
quotient for all six factors in the three primary checks. The two
corruptions that reach norm checking each repeat 102 calls; the invalid
divisor is rejected earlier. Thus the total including corruption tests
is 510 top-level recursive norm calls. The physical box is enumerated
only once. Its diagonal-coordinate calculation checked
all 49 local kernel entries and the pairing 1/48. The two passing inputs
each have six saturated original-coordinate children with exact scalar
canonical minima. The m=2 ordinary reference examined 6561 words; inverse
Gram bounds certify completeness through the incumbent. Its ball has nine
words, including the origin and eight minimum vectors. All three corruptions
(divisor, kernel, original child) were rejected.

The outer wall time was 1.154209167 seconds. The producer process used
0.201457500 seconds. The independent checker used 0.750786958 seconds
internally and 0.871622000 seconds including process startup. The panel
used 1.078389250 seconds. These nested timings are not additive new
attempts; there was one run and no retry.

The finite control demonstrates acquisition of sparse triple divisors,
their exact transport into a tensor norm, and complete line readout for
the already understood six-factor metric family. It does not establish
a generic successful dictionary, a new hard family, or global exact-SVP
coverage. The m=8 fixed-reference decline and unsupported-metric decline
are preserved. Timeout/partial-write branches were not exercised.

## Sealed bindings

- Freeze SHA256: `78a546ded7252727a81f8917d59cb7a4efb3e6470b3a50028658bcd495b9268a`.
- Aggregate SHA256: `c1fbc1d91a7a05c50592919484bff0f80ceafa8eab8885149b8a707e6ae462d7`.
- Independent result SHA256: `9585fffc5561e6303a8e40f38a493f69d738658ed6d2d013bb8fd401193318a1`.
- Final inventory SHA256: `7fd5e95dccc858e1f4898b2ece26bf66e4013d49f2f8f5e3de48b7b0febdda6e`.

Reviewed by proof_audit on 2026-12-07. This review is outside the frozen
source manifest and introduces no modification to that manifest.
