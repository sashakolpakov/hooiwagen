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

Ranks 16 and 32 report medians of three runs from the official input basis. Both counters received the same squared cap. At rank 64 all arms received the public candidate and a verified reduced basis. The fplll counter spent an additional 2.31 s selecting a basis before its timed search. A second fplll counter using the orbit inequality also reached its 300 s limit, including setup. A separate fplll run recovered its first sign pair in 0.875 s. Rotating one vector produces 128 candidates. Our completed search certified that these are all vectors attaining squared minimum **4,906,283**. Our completed run used 123.38 CPU seconds. PARI/GP reached enumeration in two fresh trials and returned no count, including one that received 150.65 CPU seconds on the same shared host. [Rank-64 PARI trial](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/pari64.md)

On rank-64 seed zero the second shell has 128 words at **4,927,443**. A full basis drawn from the first two shells attains that value as its largest squared row length. Every first lies in the same proper principal ideal, which proves optimality. [Two-shell count and basis](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank64-basis/README.md)

On the independent rank-64 seed-two input, the minimum is **4,832,793** and the complete shell has **128 signed vectors**. [Original HNF and shell replay](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank64-seed2/README.md)

At rank 128 we certified **256/256** shortest vectors in each of two proper sublattices. Two 20-minute searches of the full ideal reached only zero with a generic basis and **98 signed rotations** of Deng’s public word with a basis retaining 41 of those rotations. A full-ideal exclusion and a shorter 2013 submission on the SVP board give the certified interval **[2,000,001, 8,757,825]**. In 30 minutes at the tighter cap the search visited 1,791,864,832 nodes and recovered all 256 signed rotations of that word. All three full-ideal searches timed out. [Profile exclusion](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/profiles/README.md) · [Rank-128 inputs, counts and replay](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank128.md)

On the full rank-256 ideal the squared minimum lies between **1,440,001 and 31,360,003**. The upper endpoint proves a word exists. Exploiting rotations lowers the certified ceiling for a search covering every shortest orbit from 2⁴⁹⁰ to **2⁴⁴⁸ nodes**. The fitted test on this basis still admits more than **2³³⁷** sign-identified partial assignments at depth 112. The shortest explicit word we verified was Niharika Gauraha’s **601,161,490**. On the same reduced basis and the earlier squared cap of 33,499,932, our counter visited 90,894,336 nodes in 20 minutes. PARI/GP returned no count in either of two 20-minute runs. The run using an exactly represented binary-real Gram matrix reached enumeration. NTL’s 15-minute BKZ run found a word of squared norm 1,086,260,965. GaussSieve’s 14-minute search retained its best input row, 1,641,452,310. [Rotation certificate](code/experiments/coefficient-prime-panels/darmstadt/README.md#rotation-tests-on-the-full-ideal) · [Official submissions](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) · [Full-ideal results, CPU times and replay](code/experiments/coefficient-prime-panels/darmstadt/README.md#independent-rank-256-comparisons)

Two rank-256 sublattices do have complete answers. Gauraha’s two public words individually generate proper principal ideals. Hooiwagen enumerated **512/512** shortest vectors in each in **16.69 s** and **21.17 s** through verification. With the same generators and radii, PARI returned the same **512/512** signed vectors in **125.31 s** and **262.66 s** on the shared host. Together the two ideals generate the whole challenge ideal. Any nonzero word through the packing bound therefore requires both generators. A 48-dimensional projection excluded all 164,608 tested cosets of a sublattice generated from both words. More than 2⁸⁴⁰ other cosets pass that same projection test. [Signed counts and timing records](code/experiments/coefficient-prime-panels/darmstadt/README.md#independent-rank-256-comparisons)

At ranks 512 and 1,024 the seed-zero squared minima lie in **[1,145,701, 59,693,656]** and **[1,090,966, 115,629,375]**. The upper endpoints follow from sphere packing. The shortest words exhibited here have squared lengths **2,251,919,840,742** and **30,451,683,901,498,891,801,671**. Each generates a proper full-rank ideal whose entire first shell consists of its signed rotations. The same test closed on both seed-one inputs. The two seed-zero organizer minima remain open. [Bounds, original words and replay](code/experiments/coefficient-prime-panels/darmstadt/README.md#official-ranks-512-and-1024)

Using the earlier packet-search words, we certified the exact shortest shell in **eleven saturated rank-256 sections**. Each section contains every word of the official ideal in its specified plane over the degree-128 field. The field-norm bound lets one enumeration serve all four or seven solved sections on an input.

| Official ambient rank | Hooiwagen, all tested sections together | fplll, one section per input |
|---:|---|---|
| 512 | 4 complete shells, 256/256 each, **8.60 s** | 256/256 in **20.30 s** |
| 1,024 | 7 complete shells, 256/256 each, plus an eighth section excluded through the Approx-SVP cap, **33.32 s** | 256/256 in **34.32 s** |

The times include setup, enumeration and verification from the supplied word on a shared host. The fplll arm also received a reduced child basis. Sections on the same input share their 256 vectors. In two separate full-dimensional proper principal sublattices, independent enumeration confirmed **1,024/1,024** and **2,048/2,048** signed shortest vectors in 6.99 s and 32.89 s. [Section proofs and reproducible comparisons](code/experiments/coefficient-prime-panels/darmstadt/README.md#official-ranks-512-and-1024)

A C++ search through complete rotation orbits shortened two of the twelve shortest listed Approx-SVP entries at ranks 512 and above. At **rank 560**, Christopher Smith’s squared length fell from 320,471,848,986 to **319,265,659,143**; his rank-520 word also improved. A linear-time formula derived from the rotation calculation then shortened a separately selected rank-500 word. These runs started with the credited public vectors. [Original inputs, proof, controls and replay](code/experiments/coefficient-prime-panels/darmstadt/README.md#postprocessing-public-high-dimensional-submissions)

On the root lattice D₈, signed shifts of one shortest vector recover 16 of 112. The complete searches returned all seven orbits in 0.310 s with fplll and 0.245 s with Hooiwagen. [Comparison protocol, run records and reproduction instructions](code/experiments/coefficient-prime-panels/darmstadt/README.md) · [Complete signed vector lists](code/experiments/coefficient-prime-panels/darmstadt/shortest-vectors.json.gz)

[Research notes](notes/README.md) · [Code and saved evidence](code/README.md) · [Formalization](formalization/README.md) · [References](references/README.md) · [Historical editions](references/manuscript-editions/README.md)
