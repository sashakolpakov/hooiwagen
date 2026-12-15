# Lattice algorithms — Advent 2026

**Alexander Kolpakov — Advent 2026**

**Integral metrics, tensor tags, and exact lattice readout** collects the theory and proofs. [Reference PDF](manuscripts/reference/main.pdf) · [Standalone TeX](manuscripts/reference/main.tex) · [Five focused papers](manuscripts/README.md)

For a marked dyadic cyclotomic module of fixed native rank, a quantum algorithm lists every lattice point in a closed ball through any fixed multiple of the least squared determinant slope. It certifies the full shortest shell in expected quasipolynomial time when the origin ball reaches a nonzero vector. Beyond that range, residue equations can reduce the search rank when they separate the competing digits along a shortest vector’s path. A uniform quasipolynomial bound for exact shortest-vector search remains open. [Results and complexity bounds](notes/advent-2026-working/RESULTS_AND_REMAINING_GAP.md)

On the official Darmstadt seed-zero ideals, each fraction below counts the signed shortest vectors returned out of the complete shell. Times are wall seconds on an Apple M5.

| Rank | fplll 5.5.0, one proved shortest vector | fplll, complete Euclidean shell | Hooiwagen, complete shell |
|---:|---:|---:|---:|
| 16 | 1/32 in 0.323 s | 32/32 in 0.337 s | 32/32 in 0.276 s |
| 32 | 1/64 in 0.399 s | 64/64 in 0.428 s | 64/64 in 0.330 s |
| 64 | 240 s timeout | 600 s timeout | 128/128 in 179.16 s |

Ranks 16 and 32 report medians of three runs from the official input basis. Both counters received the same squared cap. At rank 64 all arms received the public candidate and a verified reduced basis. The fplll counter spent an additional 2.31 s selecting a basis before its timed search. A second fplll counter using the orbit inequality also reached its 300 s limit, including setup. A separate fplll run recovered its first sign pair in 0.875 s. Rotating one vector produces 128 candidates. Our completed search certified that these are all vectors attaining squared minimum **4,906,283**. At rank 256 the squared minimum remains between **1,197,304** and **33,499,932**, with the upper endpoint supplied by a packing bound.

On the root lattice D₈, signed shifts of one shortest vector recover 16 of 112. The complete searches returned all seven orbits in 0.310 s with fplll and 0.245 s with Hooiwagen. [Comparison protocol, run records and reproduction instructions](code/experiments/coefficient-prime-panels/darmstadt/README.md) · [Complete signed vector lists](code/experiments/coefficient-prime-panels/darmstadt/shortest-vectors.json.gz)

[Research notes](notes/README.md) · [Code and saved evidence](code/README.md) · [Formalization](formalization/README.md) · [References](references/README.md) · [Historical editions](references/manuscript-editions/README.md)
