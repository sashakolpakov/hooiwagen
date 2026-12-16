# Exact whole-lattice shells at ranks 54, 58 and 60

These six seed-zero organizer files represent four Euclidean isometry classes. Each has precisely two shortest vectors, a word and its negative. The norm here is the ordinary sum of squared power-basis coefficients.

| Rank | Conductor | Squared minimum | How the original computation obtained the search cap |
|---:|---:|---:|---|
| 54 | 81 | 3,750,700 | A published word |
| 54 | 162 | 3,765,423 | Archived HNF-only field-root search |
| 58 | 59 | 4,335,848 | Original Hermite normal form (HNF) and a fixed cap of 4,400,000 |
| 58 | 118 | 4,335,848 | A published word |
| 60 | 61 | 4,363,319 | Original HNF, basis reduction and a 60-dimensional BGJ1 sieve |
| 60 | 122 | 4,363,319 | Signed coordinate permutation from conductor 61 |

The verifier performs five complete enumerations. At conductor 59 it recovers all 22 signed nonzero words through 4,400,000 and compares their norms. It checks the signed permutation between the two rank-58 presentations as well as the rank-60 transfer. In rank 54 the differing minima distinguish the two lattices. The compressed fixture includes the six original text files and their SHA-256 hashes, five reduced bases, the integer search forms and a signed shortest vector for each input. The organizer distributes the original data by rank. [Rank 54](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim54.zip) · [Rank 58](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim58.zip) · [Rank 60](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim60.zip)

## Replay

Run the following command in this directory with Python 3, python-flint and a C++17 compiler. The compiler can be set through `CXX`. To replay a single direct enumeration, append its conductor, for example `python3 verify.py 81`. The verifier always checks both isometries. Every execution recompiles the integer tree from source.

```sh
python3 verify.py
```

The replay starts at the saved reduced bases and independently checks that each lies in the organizer evaluation kernel and has its full determinant. The rank-60 computation originally used BGJ1 to obtain one word, then enumerated through its squared norm to certify every tie. Replay times cover certification using the included data. They exclude the earlier basis and cap acquisition.

## Completeness

At rank 54 the verifier checks directly that the integer triangular quadratic form divided by its squared scale is a lower bound on the original Gram matrix. Exact inverse-Gram bounds contain all possible coefficient vectors through the cap. The C++ traversal takes one sign of each nonzero coefficient vector, including the boundary, and the verifier checks both signs in original coordinates.

For ranks 58 and 60, append a zero coefficient, alternating signs first for conductor twice the prime. Rotate the resulting string cyclically and subtract the omitted entry to return to the power basis. This action has order $p=n+1$ and preserves the ideal. Its invariant centered form is $V/p$, where $V=pG-ss^t$, $G$ is the physical Gram and $s$ is the vector of signed coefficient sums of the basis rows. Since $V/p\le G$, every rotation of a through-cap word meets the first inequality. The verifier checks that the sum of the second form over the orbit is at most $pG$ after scale normalization. At least one rotation therefore meets both inequalities. It enumerates their intersection with exact integer arithmetic, expands all returned vectors over the orbit and both signs, and evaluates their ordinary physical norms. For each transferred shell, a signed permutation sends the entire original source HNF into a target lattice of equal determinant.

## Rank-60 timing comparison

From the supplied conductor-61 basis and inclusive cap, forming the two search inequalities took 1.019 CPU seconds and the complete integer search took 19.403 CPU seconds. The original HNF-to-proof run took 23.649 CPU seconds, including acquisition of the word that set the cap. The ordinary fplll 5.5.0 fixed-radius counter and PARI/GP 2.17.4 `qfminim` flags 0 and 2 each reached a 120-CPU-second limit. A separate fplll run applied one BKZ-50 tour in 0.35 CPU seconds, then reached its remaining 119-second enumeration limit. Each external counter received the same initial basis or its exact Gram, the same cap and no candidate coordinates. [fplll receipt](timing/fplll.json) · [PARI flag 0](timing/pari-0.json) · [PARI flag 2](timing/pari-2.json) · [BKZ-50 repeat](timing/tuned-full.json) · [Matched setup and search clocks](timing/direct-comparison.json) · [Boundary control](timing/inclusive-control.json)

Run the following in a copy of the timing directory beside the fixture (or pass the fixture filename explicitly). The drivers write their timing receipts there. They require python-flint, PARI/GP, fplll, MPFR, GMP, pkg-config and a C++ compiler on a Unix host.

```sh
python3 pari.py 0 ../cases.json.gz
python3 pari.py 2 ../cases.json.gz
python3 run_fplll_portable.py ../cases.json.gz
python3 tuned_portable.py ../cases.json.gz
```
