# Independent review of the frozen general processor

The single frozen run and independent artifact verification passed. All
18 frozen hashes were rechecked unchanged after execution. This verifies
eight recorded outcomes; it does NOT mean eight exact minima were acquired.

| Input | Verified outcome | Evidence |
|---|---|---|
| Regression n4,Q4 | UNKNOWN, incumbent 6 | All 18 hypotheses failed in the fresh chart |
| Coupled free n8 | Exact minimum 2 | Single cover, determinant/grid exclusion |
| Dense graph n8,Q4 | UNKNOWN, incumbent 6 | All 18 hypotheses failed |
| Coupled graph n16,Q8 | UNKNOWN, incumbent 48 | All 18 hypotheses failed |
| Finite-index n8,p17 | Exact minimum 2 | Single cover, determinant/grid exclusion |
| Finite-index n16,p97 | Exact minimum 3 | Single cover, complete unary search, 177 nodes |
| Nonfree U193 plus 8R | UNKNOWN, incumbent 3 | Valid cover; child exhausted its node budget |
| Nonfree U193 plus U193 | UNKNOWN, incumbent 3 | All 18 hypotheses failed |

The stopped search records 25,001 attempted entries, including the entry
detecting the 25,000 processed-node limit. The independent checker replayed
both saved unary trees exactly, including this stopped outcome. It reran
neither GP reduction nor any old lattice optimizer.

The checker binds all eight inputs to public constructions, including the
fractional U193 basis and its determinant-one Gram. It verifies original
metric witnesses, marking, partial/completed LLL distinctions, rational
orbit charts and Hermitian conventions. Gaussian operations are replayed;
Smith indices independently bind the entire image lattice. Real field
norms use multiplication-matrix determinants, differing from the producer's
Gaussian norm method. Child Smith invariants certify saturated intersections.
Local constants, powered diagnostics, energy rounding and final cover
composition are checked. Image-divisor, score and witness corruptions reject.

The whole run took 33.22154 seconds including checking; the checker took
12.40035 seconds internally. Fixture construction/hashing took a separate
0.29181 seconds. Operation counters are instrumentation: their sum and a
lower bound from recorded Gaussian divisions are independently checked,
not a full census of native FLINT/GP work.

The regression decline is compatible with the earlier exact graph proof,
which used a different certified chart/product. The new fixed dictionary
did not reproduce it. The nonfree cover also remains incomplete until its
child resolves. No miss was retuned or replaced by an archived answer.

See [protocol](PROTOCOL.md), [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/results.json),
[independent checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/independent_results.json), and
[process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/process.json). Results hash:
`aab0f01a738c9ebf7cf2cbc7be13f13118063689dfa5d5ddbef2ff3fdf02e0d3`.
Independent-verification hash:
`372a985b0862dd388b5ba04809804c632ad9efdb06cc190b278567d03baf49bb`.
No frozen source or prior experiment changed during this review.
