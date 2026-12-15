# Full-dimensional classical GaussSieve

This comparison runs Panagiotis Voulgaris’s original C++ GaussSieve on the official Darmstadt seed-zero coefficient ideals. In the hard run the list, sampled vectors and returned words all have dimension **256**. The solver receives the archived HNF-derived BKZ-40 basis. Its numerical stopping target is one below Jia’s squared length \(731{,}054{,}363\); it receives no Jia word. Gauraha’s comparison value \(601{,}161{,}490\) is a separate verified public word. Each norm in this note is a squared Euclidean norm. [Author’s implementation and archive](https://cseweb.ucsd.edu/~pvoulgar/impl.html) · [Micciancio–Voulgaris algorithm](https://cseweb.ucsd.edu/~pvoulgar/files/sieve.pdf) · [Saved benchmark](gauss_results.json)


| Official rank and input | Shortest input row | Best output | Iterations | Maximum list | Collisions | Sieve-loop wall |
|---|---:|---:|---:|---:|---:|---:|
| 16, disguised full basis | 8,889,383 | **1,711,513** | 301 | 57 | 206 | 0.0244 s |
| 256, HNF-derived BKZ-40 | 1,641,452,310 | **1,641,452,310** | 3,123 | 3,345 | 0 | 840.29 s |

The rank-16 output matches the independently certified minimum. The determinant-one shear on each input row pair makes every control row longer than that minimum. The full-rank 256 run stopped at its predeclared wall limit. Its best output has the same grade as the shortest row supplied. It yielded no improved public word or exactness certificate. The hard subprocess took 860.53 s wall and 30.22 s CPU (user plus system) on a heavily shared arm64 machine. End-to-end input validation, search and output checks took 870.77 s; peak solver process memory was 22.17 MiB. The rank-16 subprocess took 1.92 s and the verified control pipeline 2.14 s. These finite timings include host contention.

## Replay

This needs Clang with sanitizer support, C++17, NTL, GMP, Python with python-flint, curl and tar. From this directory, build into a new path. The script checks the upstream archive’s SHA-256, retains its license, applies the [compatibility changes](gauss_port.py), and compiles locally. The archive and executable remain in that build directory. The measured native arm64 build used NTL 11.6.0, GMP 6.3.0 and Apple Clang 21.0.0. [Build script](gauss_build.sh)

    sh gauss_build.sh /tmp/darmstadt-gauss-build
    curl -fsS --data 'dimension=32&seed=0&sent=true' https://www.latticechallenge.org/ideallattice-challenge/generator.php -o /tmp/darmstadt-gauss-control.txt
    python3 gauss.py control /tmp/darmstadt-gauss-build/GSieve_beta_0_1/bin/gsieve /tmp/darmstadt-gauss-control.txt /tmp/darmstadt-gauss-control-run
    python3 gauss.py hard /tmp/darmstadt-gauss-build/GSieve_beta_0_1/bin/gsieve /path/to/ideallatticedim256index512seed0.txt /tmp/darmstadt-gauss-hard-run

Use empty output directories for new searches. To verify the measured vectors immediately, use the two authenticated official input files. These commands recompute each reported squared norm and test its coordinates against the literal HNF. The control output is also matched to the previously certified complete signed shell. [Run and verification code](gauss.py) · [Source and SHA-256 of the official rank-256 instance](../README.md)

    python3 gauss.py verify control /tmp/darmstadt-gauss-control.txt
    python3 gauss.py verify hard /path/to/ideallatticedim256index512seed0.txt

The port adapts retired NTL typedefs, widens a norm return value from 32 to 64 bits, and performs integer rounding and sampled-coordinate assembly with integer arithmetic. It keeps the author’s Klein sampler, list, reductions, queue and ordinary collision stop. Input reduction is supplied in advance. Added instrumentation sets the seed to 2560512, logs new records and enforces the extra time limit between iterations. Signed- and floating-to-integer overflow checks were enabled. The public driver checks the input basis determinant and every original congruence before launch. This procedure reports one candidate; establishing a complete shell requires a separate certificate. [Previously certified control vectors](../shortest-vectors.json.gz)
