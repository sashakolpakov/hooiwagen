# Independent acquisition and quotient review

The generic solver's mathematical interface is a rational coefficient basis for a canonical dyadic unitary ideal. Its checks of integral determinant-one Gram and integral signed scalar rotation enforce that promise. It is not an implementation for all rationally embedded ordinary unimodular lattices.

The acquisition and transfer code checks correctly:

* Transposed row HNF supplies a lower-triangular column basis. The HNF of the joined basis computes $L+\mathbb Z^n$; inverse transpose computes $L\cap\mathbb Z^n$ because both lattices are self-dual.
* Canonicalizing the supplied ideal basis preserves the lattice. The inclusion matrix in that canonical basis gives $L/(L\cap\mathbb Z^n)$, while the physical intersection basis gives $\mathbb Z^n/(L\cap\mathbb Z^n)$. No factorization or prime/root metadata enters.
* Ascending reduction by lower-triangular columns preserves already reduced coordinates. Its diagonal box gives one representative per quotient class even when the quotient is noncyclic.
* The centered representative is $x_0=y-\mathrm{shift}$, so the required target syndrome is $[\mathrm{shift}]$, with the sign used in the code. Minimal coordinate denominator is the denominator-coset order. The odd-order character justifies the asserted per-layer state bound.
* Scalar rotation is transported into the canonical basis before computing quotient orbits. Every nonzero orbit has size $2n$; counting one fiber and multiplying by orbit size is correct.
* Coordinate permutations implement full quotient addition, including prime powers. The packed full-radix word retains every coordinate, and decoding a fixed number of digits handles leading zeros correctly. Returned witnesses are verified against the original, possibly heavily sheared, basis and its Gram.

One harness defect was identified in the initial saved runs: Python SIGALRM can defer delivery during a long FLINT C call, so its 30-second alarm was not a guaranteed hard process deadline. The completed subsecond computations are unaffected. The final runner corrects this with an isolated worker and `subprocess.run(timeout=30)`, which kills and waits for the worker on expiry even if it is inside FLINT. Worker failures and atomic checkpoints are preserved; the old successful records remain archived. Checkpoints are written at preparation and orbit boundaries, not after every coordinate layer, so a timeout mid-orbit retains the last serialized boundary.

The final isolated-process run `run_20261206T224233_268962Z.json` passes all five cases. An independent artifact replay verifies the runner, worker, solver, fixture, comparison, and summary hashes and compares **every non-timing solver-result field** against `run_20261206T223906_637674Z.json`. All five dictionaries agree exactly, including all coefficients, witnesses, quotient metadata, orbit reports, and work counts. Only `setup_seconds`, `permutation_seconds`, and `seconds` are excluded. [Final deadline and artifact review](../../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/deadline_final_review.json). No solver rerun was needed for this review.

The three tiny fixtures were independently frozen here using PARI ideal arithmetic only, with no basis reduction or SVP calls. Their physical Grams are integral of determinant one and their independently checked intersection indices are 697, 289, and 49. The practical agent supplies separate ordinary enumeration and witness checks; this code review does not duplicate that computation.
