# Lattice algorithms — Advent 2026

**Alexander Kolpakov — Advent 2026**

**Integral metrics, tensor tags, and exact lattice readout** collects the theory and proofs. [Reference PDF](manuscripts/reference/main.pdf) · [Standalone TeX](manuscripts/reference/main.tex) · [Six focused papers](manuscripts/README.md)

**[What does a residue remember?](manuscripts/tensors-and-torsors/main.pdf)** Start with four expressions that all give 3 modulo 17. The new introduction uses them to explain cyclotomic towers, tensors and torsors, then reads two Darmstadt benchmark results in the original coefficient norm. [Standalone TeX](manuscripts/tensors-and-torsors/main.tex) · [Worked tutorial](docs/residues.rst) · [Sphinx documentation](docs/README.md)

For installation, benchmark replays, exact-minimum verification, registry commands, and cutoff reporting, see the [Hooiwagen field manual](MANUAL.md) — including the Hooiwagen-vs-external method map (§8.8) and the unattended strategy ladder `auto_hunt.py` in `code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-17/stock-free-hall/`.

For a marked dyadic cyclotomic module of fixed native rank, a quantum algorithm lists every lattice point in a closed ball through any fixed multiple of the least squared determinant slope. It certifies the full shortest shell in expected quasipolynomial time when the origin ball reaches a nonzero vector. Beyond that range, residue equations can reduce the search rank when they separate the competing digits along a shortest vector’s path. A uniform quasipolynomial bound for exact shortest-vector search remains open. [Results and complexity bounds](notes/advent-2026-working/RESULTS_AND_REMAINING_GAP.md)

**On the official Darmstadt rank-256, conductor-512, seed-zero input, our vector is 29.46% shorter than Niharika Gauraha’s listed vector.** Its squared length is **299,135,891**, a 50.24% reduction from 601,161,490. A separate search starting with the organizer basis beat that threshold in **160.01 CPU seconds** (586.86 seconds elapsed). On the distinct conductor-257 input, scoring all cyclic origins gives **338,906,332** against **552,357,480** for Christopher Smith’s vector, a 21.67% reduction in length. Our run took 581.46 CPU seconds. Smith reported eight seconds. Both comparisons use the 16 December 2026 standings. On 17 December the organizer listed Alexander Kolpakov’s seed-one Approx-SVP entries at ranks 128, 256 and 512. [Posted scores](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/standings/README.md) [Signed vectors and acquisition costs](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank256-cold/README.md) · [Time to the threshold](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/speed-threshold/README.md)

On the official Darmstadt seed-zero ideals, each fraction below counts the signed shortest vectors returned out of the complete shell. Times are wall seconds on an Apple M5.

| Rank | fplll 5.5.0, one proved shortest vector | fplll, complete Euclidean shell | Hooiwagen, complete shell |
|---:|---:|---:|---:|
| 16 | 1/32 in 0.323 s | 32/32 in 0.337 s | 32/32 in 0.276 s |
| 32 | 1/64 in 0.399 s | 64/64 in 0.428 s | 64/64 in 0.330 s |
| 64 | 240 s timeout | 600 s timeout | 128/128 in 179.16 s |

Ranks 16 and 32 report medians of three runs from the official input basis. Both counters received the same squared cap. At rank 64 all arms received the public candidate and a verified reduced basis. The fplll counter spent an additional 2.31 s selecting a basis before its timed search. A second fplll counter using the orbit inequality also reached its 300 s limit, including setup. A separate fplll run recovered its first sign pair in 0.875 s. Rotating one vector produces 128 candidates. Our completed search certified that these are all vectors attaining squared minimum **4,906,283**. Our completed run used 123.38 CPU seconds. PARI/GP reached enumeration in two fresh trials and returned no count, including one that received 150.65 CPU seconds on the same shared host. [Rank-64 PARI trial](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/pari64.md)

On rank-64 seed zero the second shell has 128 words at **4,927,443**. A full basis drawn from the first two shells attains that value as its largest squared row length. Every first lies in the same proper principal ideal, which proves optimality. [Two-shell count and basis](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank64-basis/README.md)

On the independent rank-64 seed-two input, the complete shell has 128 signed vectors at **4,832,793**. At rank 58 the cyclic search recovered both signs at **4,335,848**. At rank 60 our complete-shell search took **20.42 CPU seconds** from a supplied basis and cap. On the same inputs, fplll 5.5.0 and both PARI/GP 2.17.4 enumeration modes each reached a 120-CPU-second limit before completion. [Rank-64 replay](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank64-seed2/README.md) · [Non-dyadic shells and matched controls](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/non-dyadic/README.md)

On rank-128 seed zero the squared minimum lies in **[2,304,501, 8,757,825]**. The upper endpoint is attained by the 2013 SVP submission of Ishiguro, Kiyomoto, Miyake and Takagi. Its 256 signed rotations form the complete first shell in a proper subideal containing its principal ideal with relative index 86,596,770,229,539,841. The same shell follows by inclusion for all 1,040 intermediate additive lattices. Deng’s separate word supplies two earlier complete sublattice benchmarks at 14,303,762. [Original and subideal comparisons](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank128.md) · [Four-factor shell and portable verifier](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/four-factor-shell/README.md)

On the full rank-256 ideal the squared minimum lies in **[1,440,001, 31,197,725]**. An earlier determinant bound identified the 134-row section that produced the signed word of squared length 467,271,775. At the larger squared radius 31,238,506, the full ideal contains at least 129 signed rotation orbits. [Signed coordinates and acquisition](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/attained-words-dec16/README.md) · [Packing and orbit counts](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/cumulative-packing/volume_radial.md)

Gauraha’s two public rank-256 words each generate a proper principal ideal. In a serial repeat from each signed generator and organizer basis, Hooiwagen returned and verified **all 512 shortest vectors** in **1.09 and 1.20 total CPU seconds**. PARI returned the identical sets in **4.94 and 10.91 CPU seconds**, respectively. The measured speedups were **4.56× and 9.08×**. Compiling our two executables once took a further 1.84 CPU seconds. Together these two ideals generate the whole challenge ideal. Any nonzero word through the packing bound therefore requires both generators. For our own words of squared lengths 467,271,775 and 531,445,611, the respective principal ideals also have **complete second shells** at **767,981,458 and 810,032,458**. The first two shells of the 467,271,775 word also survive a 22,916,609-fold enlargement. In each of the two project words’ cyclic quotients, a single interval search and rotation symmetry exclude **2⁷³ distinct cosets** through the original squared packing bound of **31,197,725**. [Two-shell proof and replay](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank256-record-shell/README.md) · [Signed counts and timing records](code/experiments/coefficient-prime-panels/darmstadt/README.md#independent-rank-256-comparisons)

**Both rank-512 inputs have qualifying Approx-SVP words.** Their squared lengths are **241,891,857,396** and **227,078,884,453**, below the cutoffs of 274,772,303,847 and 274,583,112,094. On each input the rotations of two qualifying vectors generate the entire ideal over the integers. The packing ceilings also prove that a qualifying integral basis exists on both seeds at both ranks. At rank 1,024 the shortest vectors we have exhibited have squared lengths **33,715,925,071,433,049,071** and **33,272,215,304,152,020,619**. Both exceed the corresponding cutoffs. The full squared minima on seed zero lie in **[1,149,899, 59,525,669]** at rank 512 and **[1,092,159, 115,466,117]** at rank 1,024. [Qualifying words, generation proof and timings](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/qualifying-generators/README.md) · [Rank-1,024 results and matched timings](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/projected-224/README.md) · [Whole-ideal bounds](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/whole-four/README.md) · [Basis proof](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/short-bases/README.md)

At rank 1,024 the weighted search admits fewer nodes than ordinary enumeration by factors exceeding **2¹⁰⁴ and 2¹⁰⁹** while covering the whole ball. To recover every shortest vector, the proved factors exceed **2¹⁰⁸ and 2¹¹⁴**. These are node counts on the same bases. [Whole-ideal bounds](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/whole-ideal-current.json) · [Tree comparison](code/experiments/coefficient-prime-panels/darmstadt/benchmarks/tree-cost/README.md)

Using the earlier packet-search words, we certified the exact shortest shell in **eleven saturated rank-256 sections**. Each section contains every word of the official ideal in its specified plane over the degree-128 field. The field-norm bound lets one enumeration serve all four or seven solved sections on an input.

| Official ambient rank | Hooiwagen, all tested sections together | fplll, one section per input |
|---:|---|---|
| 512 | 4 complete shells, 256/256 each, **8.60 s** | 256/256 in **20.30 s** |
| 1,024 | 7 complete shells, 256/256 each, plus an eighth section excluded through the Approx-SVP cap, **33.32 s** | 256/256 in **34.32 s** |

The times include setup, enumeration and verification from the supplied word on a shared host. The fplll arm also received a reduced child basis. Sections on the same input share their 256 vectors. In two separate full-dimensional proper principal sublattices, independent enumeration confirmed **1,024/1,024** and **2,048/2,048** signed shortest vectors in 6.99 s and 32.89 s. [Section proofs and reproducible comparisons](code/experiments/coefficient-prime-panels/darmstadt/README.md#official-ranks-512-and-1024)

A C++ search through complete rotation orbits shortened two of the twelve shortest listed Approx-SVP entries at ranks 512 and above. At **rank 560**, Christopher Smith’s squared length fell from 320,471,848,986 to **319,265,659,143**; his rank-520 word also improved. The rank-560 orbit calculation took **0.0511 ms** with the linear-time formula, **0.3863 ms** with general polynomial correlation and **3.725 ms** with direct rotations (six-run medians). The same formula shortened a separately selected rank-500 word. These runs started with the credited public vectors. [Original inputs, proof, controls and replay](code/experiments/coefficient-prime-panels/darmstadt/README.md#postprocessing-public-high-dimensional-submissions)

On the root lattice D₈, signed shifts of one shortest vector recover 16 of 112. The complete searches returned all seven orbits in 0.310 s with fplll and 0.245 s with Hooiwagen. [Comparison protocol, run records and reproduction instructions](code/experiments/coefficient-prime-panels/darmstadt/README.md) · [Complete signed vector lists](code/experiments/coefficient-prime-panels/darmstadt/shortest-vectors.json.gz)

## Registry glimpse — our best records from Darmstadt, independent of the organizer halls

The source of truth for every vector mentioned above is the local registry
database `code/experiments/coefficient-prime-panels/darmstadt/submissions/entries.sqlite3`
(regenerable with `registry.py rebuild`; the DB itself is not in git). Current contents:

- **29,429 distinct verified signed vectors** over **2,337 organizer fixtures**
  spanning ranks 4–1024 (208 distinct ranks), each vector `Basis.verify`-checked
  against its literal HNF at ingest;
- **189 server-accepted entries** (178 Approx-SVP + 11 SVP) recorded from
  organizer `Congratulations` responses;
- best local squared norms at the low SVP ranks, tied with or near the public
  leaders (ties are archived, never resubmitted): rank 52 → 2,981,515;
  54 → 3,204,574; 56 → 3,346,066; 58 → 3,399,716; 60 → 3,037,456;
  64 → 3,861,027; 66 → 3,937,870; 70 → 4,027,791; 72 → 4,168,736.

Query it directly, e.g. best verified vector per rank:

```sh
sqlite3 code/experiments/coefficient-prime-panels/darmstadt/submissions/entries.sqlite3 \
  "SELECT i.rank, min(CAST(e.q AS INTEGER)) FROM entries e JOIN inputs i USING(hnf_sha)
   GROUP BY i.rank ORDER BY i.rank;"
```

The organizer standings pages are treated as claims to verify, not as data:
every posted vector we use is first re-verified locally, and our records are
tracked from the database outward (see [PIPELINE.md](PIPELINE.md) for the
push-button runbook).

## SVP verification vs the organizer's Gaussian-heuristic numbers

Our SVP verification is exact integer arithmetic and deliberately diverges
from the organizer's heuristic figures, which are unrealistically low in
both directions of comparison:

- **Exact here:** `Basis.verify` checks lattice membership by the HNF
  first-column congruence and recomputes the squared norm in integers.
  Exhaustive enumeration (`enum_fast`, MPFR Gram–Schmidt + GMP leaves)
  certifies minima and closures: ranks 16/18/20 have certified minima
  1,284,508 / 1,399,113 / 1,486,997, and the lattices 52-53-246, 54-81-65,
  56-87-21, 60-93-1 are proved to contain no vector below their caps.
- **Heuristic there:** the submission server prints Gaussian-heuristic
  "approximations" that are misnormalized by orders of magnitude — e.g. for
  a rank-60 fixture it reports `det(L)^(1/n) ≈ 1.98` and `λ₁(L) ≈ 1.01`,
  while the true determinant root is ≈10¹⁰ and the true shortest norm is
  ≈2·10³. The SVP cutoffs at ranks 4, 6 and 10 lie **below the exact
  minima**, so no qualifying SVP vector exists there at all — a GH-based
  cutoff cannot be attained. Where the organizer's heuristic numbers and
  exact verification disagree, the exact certificates above are the record.

[PIPELINE.md](PIPELINE.md) · [Research notes](notes/README.md) · [Code and saved evidence](code/README.md) · [Formalization](formalization/README.md) · [References](references/README.md) · [Historical editions](references/manuscript-editions/README.md)
