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


## Darmstadt challenge ideals

Both inputs use the ordinary squared Euclidean length of the published coefficient vector. Download and extract seed zero from the official [rank-64 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim64.zip) and [rank-256 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim256.zip). The verifiers check the original HNF bytes and the defining congruences.

At rank 64, conductor 128, the public [Walter White vector](https://www.latticechallenge.org/ideallattice-challenge/solution.php?id=249&filename=alphasvphalloffame.txt) has squared length 4,906,283. Its 128 signed rotations form the complete shortest shell. For the reduced row basis with Gram matrix \(G\), the verifier checks two triangular forms with nonnegative weights. The first lies below \(G\). The second has average below \(G\) over the 64 cyclic rotations. Every word through the public radius has a rotation passing both tests. Integer traversal, original-coordinate repricing and rotation recover the full shell. The original cached traversal took 151.03 seconds on a shared arm64 host. A separate uncached traversal took 182.64 seconds, with the same 3,247,613,667 nodes. These times begin with the reduced basis and incumbent and exclude compilation, reduction and the 0.83-second weight fit. [Certificate data](darmstadt/rank64.json) · [Replay](darmstadt/rank64.py)

At rank 256, conductor 512, the index is the prime \(P\). For a nonzero original word \(x\), the integral cofactor \(A=(x)/I\) satisfies \(q(x)^{128}\ge P N(A)\) by Parseval and AM–GM. Its norm to each subfield must cancel the input prime's class. The two tests use the fields generated by \(\zeta_m-\zeta_m^{-1}\) at \(m=64,128\), with cyclic subgroups of orders 17 and 21,121. Exact principal-ideal identities certify the labels. In the larger subgroup a nonpower residue at 5,406,977 certifies the proposed generator's order. The smallest possible odd prime-ideal norm is 7,681 and the dyadic prime is principal. Below \(7{,}681^2\) there is at most one odd factor. Of 4,294 prime-power norms tested, the first compatible common orientation occurs at 17,049,089, with four places surviving. This gives \(q(x)\ge1{,}193{,}729\). The classical replay took 285.24 seconds. Blichfeldt's bound gives \(\mu\le\lfloor(2/\pi)(129!P)^{1/128}\rfloor=33{,}499{,}932\). Huiwen Jia's verified public word has squared length 731,054,363. [Class test](darmstadt/verify.gp) · [Measured result](darmstadt/rank256.json) · [Published Jia vector](https://www.latticechallenge.org/ideallattice-challenge/solution.php?id=83&filename=alphasvphalloffame.txt)

From this directory, with python-flint, a C++17 compiler and PARI/GP installed, run

```sh
c++ -O3 -std=c++17 darmstadt/orbit.cpp -o /tmp/darmstadt-orbit
python3 darmstadt/rank64.py /path/to/ideallatticedim64index128seed0.txt /tmp/darmstadt-orbit
python3 darmstadt/cofactors.py /path/to/ideallatticedim256index512seed0.txt
```
