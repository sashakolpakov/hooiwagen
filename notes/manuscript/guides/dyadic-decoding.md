# Exact decoding of dyadic cyclotomic ideals

**Alexander Kolpakov — Advent 2026**

The research announcement states the deterministic, factorization-free bounds for exact Euclidean SVP and CVP on dyadic cyclotomic ideals. It gives an infinite polynomial-time family with trivial Galois stabilizer, explains which prime-ideal distributions the bounds cover, and illustrates exact decoding with a fractional example. The input is a rational ideal basis in power-basis coordinates and, for CVP, a rational target. [Ideal announcement](../../../manuscripts/dyadic-ideals/main.pdf) · [Announcement source](../../../manuscripts/dyadic-ideals/main.tex)

The main paper gives the complete ideal-basis algorithm and its proofs in *The algorithm from an ideal basis* and *An arithmetic bound for the measured width*. The infinite family and both sampling results are proved in *Where the gain occurs*. The reference volume develops the underlying prime descent, the ramified recursion, and the extensions to invariant metrics and higher-rank modules. [Main paper](../../../manuscripts/small-carries/main.pdf) · [Main source](../../../manuscripts/small-carries/main.tex) · [Reference volume](../../../manuscripts/decoding-theory/main.pdf) · [Reference source](../../../manuscripts/decoding-theory/main.tex)

For a block degree $d$ dividing $n$, remove the residual ramified exponent $r=v_\pi(I)\bmod(n/d)$, where $\pi=1-\zeta$. The largest cut index $W_d$ of the resulting ideal in the bit-reversed block order gives a running time of $2^{O(d)}W_d^3\operatorname{poly}(\beta)$, with $\beta$ the binary input length. The arithmetic bound charges only differences from the median odd-prime valuation above each subfield prime. In particular, an arbitrary ideal extended from degree $O(\log^2 n)$, any signed power of $\pi$, and $O(\log n)$ signed prime factors above polynomial-size rational primes can be decoded in $\exp(O(\log^2 n))\operatorname{poly}(\beta)$ time. [Block-profile proof](../src/dyadic-decoding/block-profile.tex)

The benchmark computes all cut indices and the projected block ideal directly from the basis. Its degree-16 and degree-32 examples combine large extended powers, positive and negative ramification, and three odd primes. The interior cut indices alternate between 843,217 and 49,601 in both examples. The program checks every width against an independent local calculation. [Numerical examples](../src/dyadic-decoding/ideal-evidence.tex) · [Block-profile benchmark](../../../code/manuscript/dyadic-decoding/block_profile.py)

The projected-block solver takes a rational basis, the chosen degree, and an optional target. It reproduces the integral and fractional degree-eight examples in the announcement and checks all six returned distances against enumeration in the original lattice. It uses exact finite enumeration for the local searches. The proof of the uniform dimension bound invokes the Micciancio–Voulgaris algorithm. [Projected-block solver](../../../code/manuscript/dyadic-decoding/block_decode.py)

## Run the benchmark and the reference decoders

These commands start at the root of the extracted archive. These programs use Python 3 and SymPy 1.14. To install the dependency in a virtual environment, run `python3 -m pip install sympy`.

```sh
python3 manuscript/dyadic-decoding/block_profile.py
python3 manuscript/dyadic-decoding/block_decode.py
python3 manuscript/dyadic-decoding/ramified_decode.py
python3 manuscript/dyadic-decoding/basis_decode.py
```

From the directory containing these modules, pass a square rational matrix whose **columns** generate the ideal. The block-profile function measures the costs for a chosen block degree. The coefficient decoder returns one witness, its exact squared length or distance, and the cut widths of the odd part. Its built-in regression compares 78 answers with independent full-ideal decoding, including negative valuations. [Block-profile API](../../../code/manuscript/dyadic-decoding/block_profile.py) · [Fractional-ideal decoder](../../../code/manuscript/dyadic-decoding/ramified_decode.py)

```python
from block_profile import block_profile
from ramified_decode import decode_ideal

basis = [[1, -1], [-1, -1]]  # the Gaussian ideal (1-i)
profile = block_profile(basis, degree=1)
print(profile.residue, profile.widths)
nearest, distance, odd_widths = decode_ideal(basis, target=(1, 0))
shortest, minimum, _ = decode_ideal(basis)
```

There is also a decoder for any full rational lattice in supplied Euclidean coordinates. It accepts an optional coordinate order and defaults to the given order. Its tests include a 101-digit coordinate period. [Lattice basis decoder](../../../code/manuscript/dyadic-decoding/basis_decode.py)

```python
from fractions import Fraction
from basis_decode import decode

basis = [[2, 1], [0, 1]]
nearest, distance, widths = decode(basis, [Fraction(1, 3), Fraction(2, 3)])
shortest, minimum, _ = decode(basis)
```

The binary graph solver takes the coefficients of the multiplier, constant term first, and returns a shortest pair of integer words. In the example below the two halves of the multiplier agree, so an input supported on opposite sites gives zero output. Run this from the root of the research bundle. [Binary graph solver](../../../code/experiments/uniform_ring_graph.py)

```python
from experiments.uniform_ring_graph import binary_shortest

assert binary_shortest((1, 1, 1, 1)) == ((1, 0, 1, 0), (0, 0, 0, 0))
```

## Companion results and experiments

The reference volume includes the proofs for arbitrary-modulus power gadgets, tensor factors and the measured block-width algorithm. It also develops hidden subfield metrics, congruences in modules of higher rank, self-dual negacyclic codes, and NTRU-form graphs. It gives a denominator bound for shortest vectors after removing checks and proves a lower bound on the cut width for a single split check. Its fixed-rank algorithm uses a bounded-error quantum isometry search and has a separate cost depending on the submodule index. The numerical programs below run classically. [Companion paper](../../../manuscripts/decoding-theory/main.pdf) · [TeX source](../../../manuscripts/decoding-theory/main.tex)

Run the Python files from the archive root with `python3`. Use `gp -q -f` for the GP file. The combined reproducer, the semilinear decoder checks, and the self-dual classification call PARI/GP from the executable search path. The Cartesian-width check also uses SymPy.

| Experiment | What it verifies |
| --- | --- |
| [Uniform ring multipliers](../../../code/experiments/uniform_ring_graph.py) | Enumerates the full residue ring, including all 65,536 degree-16 binary multipliers. Tests the linear-time shortest-vector rule and counts ties. |
| [Uniform module congruences](../../../code/experiments/uniform_module_check.py) | Enumerates rectangular matrices in fully uniform and systematic form. In degree four, 2,359,296 of the 16,777,216 full binary two-by-three matrices have only the 24 coordinate minimizers. |
| [Uniform digit multipliers](../../../code/experiments/digit_density.py) | At degree 16 exactly 11,136 of 65,536 units modulo 65,537 have only the 64 carry minimizers. Compares prime and composite moduli. |
| [Rounded split-prime checks](../../../code/experiments/native_digit_slopes.py) | Verifies 24 distinct multipliers at a common digit base and compares an exact graph minimum with every rotated two-monomial minimum. |
| [Matching encoded by two digit strings](../../../code/experiments/digit_matching.py) | Tests all 256 masks for a three-dimensional matching problem on three parts of size two at each of three moduli. An independent 16-coordinate check computes both closest distances and counts. |
| [Shortest vectors in coupled strings](../../../code/experiments/digit_filtration.py) | Compares the digit-by-digit search with direct syndrome decoding on 702 scalar inputs. Rank-two examples exhibit minima occupying one, two and three positions. |
| [Reduction to a unit multiplier](../../../code/experiments/coupled_digits.py) | Reconstructs the original squared minimum at split primes 17 and 113 by exact enumeration of the coupled lattice. |
| [Width-one reduction](../../../code/experiments/width_one_graph_replay.py) | Compares original and reduced Gram matrices by exact enumeration and exhibits failure at an insufficient evaluation integer. |
| [Binomial subideals](../../../code/experiments/radix_prime_cvp.py) | Prices all cosets at three large split primes, including a 1,895-bit prime in degree 512. Uses PARI to certify primality and independently checks the small instances by exhaustive search. |
| [Frobenius-orbit widths](../../../code/manuscript/dyadic-decoding/orbit_width.py) | Exhausts ternary rank-two graph multipliers in degrees 4 and 8. In degree 64 it checks one multiplier for every possible orbit size. |
| [Graphs with complementary slopes](../../../code/experiments/sign_graph_decode.py) | Checks exact closest distances and ties by exhaustion in degree 4, a composite-modulus graph, a length-32 example of squared minimum 386, and graphs of lengths 512 and 1024 at modulus 12289. |
| [Semilinear block decoding](../../../code/experiments/semilinear_block_decode.py) | Compares the binary recursion with exhaustive search, checks 18 mixed-prime cases by exact ellipsoid enumeration, and decodes in a supplied quartic metric chart. |
| [Self-dual negacyclic classification](../../../code/experiments/self_dual_negacyclic.py) | Classifies degree-32 self-dual codes at 193 and its square, checks ideal equalities, and enumerates representative shortest shells. |
| [Mixed widths](../../../code/manuscript/dyadic-decoding/mixed_width.py) and [signed exponents](../../../code/manuscript/dyadic-decoding/mixed_signed.py) | Checks the product at 2 and 3 through degree 1024 against even-sum lattice decoding, and verifies fractional witnesses in degree 8. |
| [Combined reproducer](../../../code/manuscript/dyadic-decoding/reproduce.py) and [denominator certificate](../../../code/experiments/denominator_auxiliary_certificate.py) | Independently enumerates two fractional target ellipsoids, runs the graph and Jacobi examples, and checks the rational intervals for the bound 1.23. |
| [Cyclic distance transform](../../../code/experiments/cyclic_syndrome_transform.py) and [independent GP baseline](../../../code/experiments/cyclic_syndrome_gram_baseline.gp) | Compares fast and direct updates, counts ties, and independently decodes the degree-1024 instance at 97. |
| [Mixed-prime block CVP](../../../code/experiments/mixed_prime_block_cvp.py) | Compares the dense and sparse solvers on the degree-64 product at 17 and 257. |
| [Cartesian width](../../../code/experiments/single_check_cartesian_width.py), [ternary shells](../../../code/experiments/single_check_ternary_shell.py), and [split-prime window](../../../code/experiments/single_check_window.py) | Checks the local Gram factors and a weighted counterexample, constructs shortest words at 12289, and counts all optima through squared length five in the degree-64 prime interval. |

The optional quantum cap comparison uses a separate [shifted trace bound](../../SHIFTED_TRACE_BOUND_EXACT_SVP.md), its [trace certificate](../../TRACE_BOUND_EXACT_SVP.md), and [dyadic norm completion](../../DYADIC_NORM_COMPLETION.md). Its [numerical certificate](../../../code/experiments/shifted_trace_bound.py) requires python-flint.

## Build the announcement and reference volume

From the repository root, use TeX Live and latexmk. Historical source archives retain their own internal paths and build instructions.

```sh
python3 code/build_manuscripts.py --title dyadic-ideals --build
python3 code/build_manuscripts.py --title decoding-theory --build
```
