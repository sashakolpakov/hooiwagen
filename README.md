# hooiwagen

Exact shortest- and closest-vector algorithms for power gadgets and lattices over power-of-two cyclotomic fields. This repository contains proofs, implementations, exact numerical checks, and the research record toward a general quasipolynomial algorithm.

The current results include deterministic polynomial-time exact decoding of fixed-base power gadgets at every modulus; quasipolynomial exact SVP for trinomial-generated ideals of quasipolynomial primitive height; polynomial-time recovery of every shortest vector for coefficient-dominant generators; and an ideal-basis decoder whose measured block widths give unconditional quasipolynomial families. The papers also prove sharp CVP hardness boundaries and shortest-shell results for uniform ring graphs.

**The general fixed-rank dyadic SVP problem with arbitrary invariant metrics remains open.** Structured-family theorems and uniform-ensemble results have different hypotheses; the manuscripts state these explicitly.

The [Advent 2026 working manuscript](manuscript/advent-2026-working/INTRODUCTION.md) now includes complete fixed-radius affine balls and sublinear approximation at every fixed cyclotomic module rank. Its new [Sections 19K–19M](manuscript/advent-2026-working/FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19k-connected-supports-acquired-banks-and-an-original-grade-cutoff) give certified support-search cutoffs, exact physical compatibility methods, and logarithmic-radius lists under a stated hidden-embedding condition. Unrestricted exact recovery and practical performance remain open.

The manuscript's [current results and remaining gap](manuscript/advent-2026-working/RESULTS_AND_REMAINING_GAP.md) separates unconditional bounded-radius and approximation guarantees from exact-search coverage and practical validation. The [independent results audit as of 7 December 2026, 19:37 Toronto](AS_OF_RESULTS_AUDIT_2026_12_07_1937_ET.md) reviews the earlier published input theorem, constructive membership and projected-image certificates, exact support readout, fixed-energy results, saved computations, and the then-remaining global bound. It preserves that earlier snapshot and is a source and saved-evidence review, without rerunning experiments or formal builds.

| Read | Purpose |
| --- | --- |
| [Power-gadget announcement](manuscript/power-gadget/power-gadget.pdf) | Results, motivation, proof ideas and pointers |
| [Cyclotomic-ideal announcement](manuscript/dyadic-decoding/dyadic-decoding.pdf) | Results, scope and proof pointers |
| [Small Carries, Large Moduli](manuscript/exact-decoding.pdf) | Full paper with proofs of the main results |
| [Reference Theory for Exact Lattice Decoding](manuscript/dyadic-decoding/dyadic-companion.pdf) | Extended proofs, reductions and theory |

The [manuscript guide](manuscript/GUIDE.md) maps results to proofs and experiments, explains input assumptions, and gives build commands. Start the executable checks with:

```sh
python3 -B manuscript/power-gadget/verify.py
python3 -B manuscript/power-gadget/tensor_check.py
python3 -B manuscript/dyadic-decoding/block_decode.py
```

The first two use standard Python; the ideal decoder also needs SymPy. Further dependencies and replay commands are in the guide and the two manuscript directories.

Earlier work remains indexed in the [repository audit](REPOSITORY_AUDIT.md), [result index](REPOSITORY_RESULT_INDEX.md), and [detailed research overview](RESEARCH_OVERVIEW.md). The [acquisition handoff](ACQUISITION_RESEARCH_HANDOFF.md) records the unresolved minimum-containing selection problem, including frozen failures and work counts.
