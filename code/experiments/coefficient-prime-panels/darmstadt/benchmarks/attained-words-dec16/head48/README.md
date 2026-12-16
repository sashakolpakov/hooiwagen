# Closest completions under 48 free coefficients

On four official Darmstadt ideal-lattice inputs, fix the first 48 rows of the supplied 112-row integer frame and write `H` for their integral span. Let `w` be the supplied signed word. For every negacyclic rotation `v = X^j w`, with `0 ≤ j < n`, the unique minimum of the affine lattice `v + H` is `v` itself. Thus all 48 head coefficients can vary by arbitrary integers simultaneously. Global negation gives the same conclusion for `−v + H`. The count below is per indexed rotation, before global negation. The theorem is restricted to each individual translate and leaves the full challenge ideals open. [Organizer's rank-512 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim512.zip) · [Organizer's rank-1,024 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim1024.zip)

| Rank | Seed | Exact squared norm | Rotations closed by gap test | Remaining rotations closed by enumeration | Enumeration nodes | Replay CPU (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 512 | 0 | 489,983,142,723 | 475 | 37 | 5,309 | 0.72 |
| 512 | 1 | 575,923,014,045 | 472 | 40 | 19,903 | 0.79 |
| 1,024 | 0 | 3,128,618,261,026,091,563,594 | 1,011 | 13 | 12,397 | 2.78 |
| 1,024 | 1 | 3,202,581,355,953,633,221,191 | 1,002 | 22 | 64,868 | 3.06 |

## Replay

From this directory, run the following commands. On Linux, `sha256sum -c SHA256SUMS` also checks the file list.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

The verifier uses Python and python-flint, tested with Python 3.14.6 and python-flint 0.9.0. It needs no network, external executable, original checkout or precompiled search kernel. An optional argument selects one fixture, for example `python3 -B verify.py 1024-1`. Each output line reports the source hashes, grade, gap and tree counts, and CPU time. An invalid fixture, inconsistent interval or competing word raises an error. The archived run covers all four fixtures.

The compressed fixture file holds each original 112-row signed frame, the signed target with its 112 integer coefficients, and a unimodular 48-by-48 row transformation. It also carries the previous proof receipts. The verifier reconstructs the organizer's HNF bytes from the modulus, evaluation root, rank, conductor and seed. It checks each HNF, signed record and full frame against a separately pinned SHA-256 digest, verifies all 112 original rows by modular evaluation, reconstructs the signed target, and checks its HNF membership and ordinary coefficient norm. Basis acquisition and the search that originally discovered each target are upstream costs. Replay begins with these supplied data. The measured times include opening the fixture, authenticating the input, forming the physical Gram, pricing all rotations, and completing the residual trees. They exclude interpreter startup.

## Certificate

Write the unimodularly changed head rows as `b_i`, their Gram–Schmidt vectors as `b_i*`, their positive squared lengths as `d_i`, and their readings on the rotated word as `c_i = <v,b_i*>`. Every nonzero correction has a largest nonzero integer coefficient index `j`. All projections above that index are unchanged. The lower indices can together save at most the original projection energy `Σ_{i<j} c_i²/d_i`. If `d_j − 2|c_j|` is larger than this sum, then it is positive and the cost increase in coordinate `j` is at least `d_j − 2|c_j|` for every nonzero integer coefficient. The verifier rounds each term of the sum upward before this strict comparison.

A fraction-free integer elimination constructs integral orthogonal multiples of the Gram–Schmidt vectors. Their exact Gram and diagonal pairings are checked in the original metric. All target readings use literal signed negacyclic rotations. This keeps both the gap comparison and the residual search integral.

For a remaining index `j`, later correction coefficients vanish. A tie or improvement can spend at most `Σ_{i≤j} c_i²/d_i` in the first `j+1` orthogonal coordinates. The verifier scales squared lengths by 4096² and bounds this budget from above term by term. In each coordinate it encloses the scaled physical reading by exact integer square roots. The squared distance of the resulting interval from zero bounds the true cost from below. Enumeration descends from `j`, requires its coefficient to be nonzero, and retains both signs and both closed endpoints. Any outer leaf is repriced using all original physical coordinates. For these four fixtures, zero nonzero-correction leaves survive even the outward enclosure. The zero correction realizes equality by direct physical verification.

## Independent unrotated check

The most expensive residual was rotation zero of rank 1,024 seed 1. The packaged verifier visited 64,603 nodes for its 29 possible largest nonzero indices. A separate native check swapped the first two reduced rows, appended the target to make a 49-by-49 physical Gram, and subtracted the exact perpendicular Schur complement before its interval traversal. It visited 64,623 nodes and reached one outer leaf, the zero correction, in 0.0184 kernel CPU seconds after 0.815 seconds of setup and 1.115 seconds of compilation. Its original receipt is retained verbatim as `1024-1/prior-origin.json` in the fixture archive, SHA-256 `abd3ae7496dfe96d3ab1d38bfcab6f1ae8068f79694f8f80ada7f397f624f82c`. The earlier guarded residual-tree receipt is also retained inside that fixture. The packaged verifier establishes this last case alongside the other 3,071 rotations in the same offline run.

## Two additional coefficients at rank 512

On seeds zero and one, allow all 48 head coefficients and any two of the last 64 coefficients in the supplied 112-row frame to range over the integers. The origin is the only word with squared length at most **489,983,142,723** or **575,923,014,045**, respectively. The same holds after a unimodular change of the last 64 rows based on their projections off the head. Consequently a word in either frame that matches or improves the recorded length must use at least three of these coefficients in each of the two coordinate systems.

For each of the 2,016 pairs, the verifier projects off the head and exhausts the integer points in the resulting closed ellipse. It then searches every distinct surviving tail with all integer head corrections, using a lower Gram matrix checked against the original physical rows. The literal and changed coordinates on seed zero have 4,907 and 4,920 nonzero projected tails. On seed one the counts are 5,406 and 5,266. The full check took 3.52 and 3.74 CPU seconds per seed after compilation.

Run `python3 -B verify-pairs.py` with python-flint and a C++17 compiler. It uses the same archived source frames as the translated-word proof. [Verifier](verify-pairs.py) · [Gram matrices and coordinate changes](pair-grams.json.gz) · [Integer traversal](pair-head.cpp) · [Replay results](pair-replay.jsonl)
