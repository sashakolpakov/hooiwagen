# Coefficient prime-ideal checks

Both panels use the coefficient Euclidean metric on the ring with defining polynomial \(X^{1024}+1\). Python 3 and python-flint run the census. Some checks also use PARI/GP, fplll and a C++17 compiler. Run the commands below in this directory with assertions enabled and write fresh timed outputs to separate files. The exception checker verifies the hash of the original 128-bit panel.

| Preselected inputs | Original places | Exact minima |
| --- | ---: | --- |
| All primes from 1,024 through 2,048 | 1,056 | All 137 rational primes, using Galois transport to conjugate places |
| First prime at or above \(2^{127}\) in each odd class modulo 64 | 192 | 29 of 32 in the initial rank-16 search, followed by two rank-32 searches and one rank-64 parity calculation |

```sh
python3 prime-census.py --output /tmp/census-replay.json
python3 prime-census-ldl-check.py prime-census.json prime-census-128bit.json
python3 prime-census-check.py prime-census.json
python3 verify_prime_transports.py
python3 prime-census-128bit.py --output /tmp/panel-replay.json
python3 prime-exceptions-128bit.py
python3 prime-census-128bit-eigen.py --output /tmp/eigen-replay.json
python3 prime-glue.py --plain --output /tmp/glue-replay.json
```

The integer LDL replay proves 123 small-rank lower bounds in the first panel and 29 in the second. The sparse checker proves the remaining 14 lower bounds in the first panel by exact meet-in-the-middle arithmetic. Its additional PARI floating-point enumeration is a numerical cross-check. The transport checks verify original membership and squared length.

At the last 128-bit prime, the rank-64 coefficient section has an involution with two isometric rank-32 eigensections of minimum 1,068. A hypothetical shorter word would have nonzero components after projection and doubling, with squared lengths summing to at most 4,268. The smaller component costs at most 2,134 and the larger at most 3,200. The plain parity replay enumerates those closed balls, matches the 31 free parity bits, and checks all prospective improvements in the original metric. [Recorded parity result](prime-glue-plain.json)

A matched selective search visits only the partner parity classes requested by the light words. At the 128-bit prime this reduced enumeration from 56.881 to 2.278 seconds. At the first 160-bit prime congruent to 63 modulo 128, both methods certified squared minimum 4,095, with enumeration times of 44.046 and 1.005 seconds and total case times of 46.899 and 3.467 seconds. Both arms checked all 32 original places at each prime. The original measurements excluded compilation and prime selection. To compare the arms on one verified basis, run `python3 prime-parity-controls.py --bits 160` (or `--bits 128`). [Matched control results](prime-parity-controls.json) · [Replay driver](prime-parity-controls.py) · [Selective matcher](prime-parity-selective.cpp)

A separate degree-32 instance has thirteen checks above a single 182-bit split prime. The supplied seed, primality proof and cap are explicit. Running `python3 native-split-mask-check.py` verifies all 64 shortest words in the original thirteen congruences. [Recorded split-mask result](native-split-mask-check.json)

For a separate 207-bit prime at degree 32, run `python3 sparse-subideal-first-shell.py`. Starting from the prime and evaluation root, it checks primality, tests all 1,985 allowed tails, and certifies 64 shortest words of squared length 10,611. The separate two-coordinate search computes the least binomial subideal index (3,043 bits). [Recorded sparse-subideal result](sparse-subideal-first-shell.json)

At rank 64, retain three of the four roots above one lower place in the supplied coefficient basis. At \(p=65{,}537\) the squared minimum is 5. At the least prime above \(2^{40}\) congruent to 1 modulo 128, \(p=1{,}099{,}511{,}628{,}161\), it is 52. Each shell consists of 32 child words in four possible packet positions. Run `python3 punctured-fibers.py` with python-flint and a C++17 compiler. It reconstructs both inputs, verifies the child minima, checks the mixed branches and verifies all 128 vectors of each shell against the three retained roots. [Closed-shell verifier](punctured-fibers.py) · [Pair enumeration](punctured-pairs.cpp)

The matched comparison starts each trial from the same prime and ordered roots, reconstructs the original rank-64 HNF, and times a fresh process through original-coordinate verification. Both shell methods use the same native C++17 closed-ball enumeration engine and the same cap. Direct enumeration uses the full LLL-reduced basis and sign symmetry. The packet method uses the rank-16 child and, when necessary, searches adjacent pairs with two remaining affine packet costs. The fplll 5.5.0 SVP command returns one word. A timeout ends further repetitions for that case and method. [Benchmark driver](punctured-compare.py) · [Raw trials and environment](punctured-compare.json)

| Prime | Packet shell, supplied cap | Packet shell, cap acquired | Direct rank-64 shell, supplied cap | fplll SVP, cap-free |
| --- | ---: | ---: | ---: | ---: |
| 65,537 | 0.178 s | 0.263 s | 0.340 s | 0.316 s |
| 1,099,511,628,161 | 5.916 s | 5.341 s | 15 s search limit reached | 15 s search limit reached |

Successful times are medians of three serial runs on an Apple M5. The cap-free packet method runs fplll on the rank-16 child, verifies its returned word and uses its computed squared length as the original incumbent. On the 41-bit prime the packet trials ranged from 4.941 to 5.976 seconds with the supplied cap and from 4.572 to 10.873 seconds in the separate cap-free series. One-time compilation took 1.556 and 1.183 seconds respectively. On this input an additional BKZ-20 preprocessing pass of up to four loops took 0.116 and 0.125 seconds for the two direct methods, and both searches again reached their 15-second limit. The packet search reduced 227,328 nonzero light pairs to 7,104 residue orbits. An earlier optimized replay timed just the pair and affine searches at 3.34 seconds. To repeat the comparison, run `python3 punctured-compare.py --output /tmp/punctured-compare.json` with python-flint, fplll and a C++17 compiler available.

The drivers now check integer ranges on each native input before search. A separate `python3 punctured-compare.py --range-audit` replay regenerated the six LLL, BKZ and packet search inputs and matched their original HNF digests. The recorded trials precede this check and the node-counter overflow guard. Checking a prepared input took 0.24–14.72 ms in the separate replay. The raw record includes the regenerated payload hashes, operation bounds and the digest of the original timing report.

## Darmstadt challenge ideals

The comparisons use ordinary squared Euclidean length in the published coefficient coordinates. For the three smaller ranks, download seed zero from the official [rank-64 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim64.zip), [rank-128 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim128.zip) or [rank-256 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim256.zip). The verifiers check the original HNF bytes and the defining congruences.

At rank 64, conductor 128, the [April 20, 2015 submission by Walter White](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) has squared length 4,906,283. Its 128 signed rotations form the complete shortest shell. For the reduced row basis with Gram matrix \(G\), the verifier checks two triangular forms with nonnegative weights. The first lies below \(G\). The second has average below \(G\) over the 64 cyclic rotations. Every word through the public radius has a rotation passing both tests. Integer traversal, original-coordinate repricing and rotation recover the full shell. The original cached traversal took 151.03 seconds on a shared arm64 host. A separate uncached traversal took 182.64 seconds, with the same 3,247,613,667 nodes. These times begin with the reduced basis and incumbent and exclude compilation, reduction and the 0.83-second weight fit. [Certificate data](darmstadt/rank64.json) · [Replay](darmstadt/rank64.py) · [fplll comparisons, signed counts and reproduction package](darmstadt/README.md)

At rank 128, conductor 256, seed zero, the full squared minimum lies between **2,304,501 and 8,757,825**. The upper endpoint is attained by the 2013 SVP-board entry of Ishiguro, Kiyomoto, Miyake and Takagi. The 256 signed rotations of Deng’s separate approximation-board entry form the complete shortest shell of two verified proper sublattices, one of index four in the other. [Class certificate, full-ideal trials and signed counts](darmstadt/benchmarks/rank128.md)

At rank 256, conductor 512, Parseval and AM–GM give \(q(x)^{128}\ge P N((x)/I)\) for every nonzero word. Class-group tests in degrees 16 and 32, together with exact unit-ball enumeration on two degree-64 ideals, exclude every cofactor norm through 35,000,000. Of the 2,256 additional norms above 25,000,000, two passed the first class test. At each prime the eight orientations permitted in degree 32 and the sixteen permitted in degree 16 were disjoint. A complete real-profile exclusion raises the squared lower bound from 1,200,456 to **1,440,001**. The upper bound is **31,197,725**. At squared length at most 31,238,506, the integrated certificate also guarantees at least 129 signed rotation orbits. Our shortest exhibited word on seed zero has squared length **299,135,891**, improving Niharika Gauraha’s listed **601,161,490**. [Signed coordinates and timed controls](darmstadt/benchmarks/rank256-cold/README.md) Her second word has squared length 655,135,883. The earlier basis comparison used Huiwen Jia’s word of squared length 731,054,363. [Rank-256 certificate, costs and replay](darmstadt/README.md#rank-256-cofactor-lower-bound) · [Original class screen](darmstadt/rank256.json) · [Darmstadt’s dated submissions](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) · [Verify the original vectors](darmstadt/benchmarks/public_words.py)

At ranks 512 and 1,024, mixing degree-128 packets produced shorter original words on both inputs. A norm bound and exact enumeration then certified 256 signed shortest vectors in each of eleven saturated rank-256 sections. The remaining tested section at rank 1,024 contains no nonzero word through the Approx-SVP cap. [Attained words, exact counts and replay](darmstadt/README.md#official-ranks-512-and-1024)

From this directory, with python-flint, a C++17 compiler and PARI/GP installed, run

```sh
c++ -O3 -std=c++17 darmstadt/orbit.cpp -o /tmp/darmstadt-orbit
python3 darmstadt/rank64.py /path/to/ideallatticedim64index128seed0.txt /tmp/darmstadt-orbit
python3 darmstadt/cofactor_extension.py /path/to/ideallatticedim256index512seed0.txt
python3 darmstadt/cofactor_extension.py /path/to/ideallatticedim256index512seed0.txt --from-20m
```

## Small-prime involution controls

At original rank 2,048, two primes each at reduced degrees 128 and 256 gave squared minima 6, 6, 5 and 6. Both methods checked an attaining word at every conjugate place, 384 places in total. On these four frozen inputs the direct sparse coefficient search took 0.391 s in aggregate and the selective parity search took 3.228 s. Times include the solver subprocesses and exclude compilation, setup and transport verification. These single runs complement the 128- and 160-bit comparisons above. From this directory, `python3 prime-low-controls.py` replays both integer searches and verifies the original congruences. [Four measured controls and original words](prime-low-controls.json) · [Replay driver](prime-low-controls.py)
