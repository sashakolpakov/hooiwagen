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

A separate degree-32 instance has thirteen checks above a single 182-bit split prime. The supplied seed, primality proof and cap are explicit. Running `python3 native-split-mask-check.py` verifies all 64 shortest words in the original thirteen congruences. [Recorded split-mask result](native-split-mask-check.json)

For a separate 207-bit prime at degree 32, run `python3 sparse-subideal-first-shell.py`. Starting from the prime and evaluation root, it checks primality, tests all 1,985 allowed tails, and certifies 64 shortest words of squared length 10,611. The separate two-coordinate search computes the least binomial subideal index (3,043 bits). [Recorded sparse-subideal result](sparse-subideal-first-shell.json)
