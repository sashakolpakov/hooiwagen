# Darmstadt rank 128, conductor 256, seed zero

Two public submissions give different benchmark caps on this official ideal. In the SVP hall, Tsukasa Ishiguro, Shinsaku Kiyomoto, Yutaka Miyake and Tsuyoshi Takagi submitted a word in 2013 with displayed norm 2,959. Its 128 signed coordinates give squared norm **8,757,825**. In the Approx-SVP hall, Xixuan Deng’s 2023 submission has displayed norm 3,782 and squared norm **14,303,762**. Both words pass the same original HNF congruence. [SVP hall](https://www.latticechallenge.org/ideallattice-challenge/svphalloffame.php) · [Approx-SVP hall](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) · [Input and word verifier](rank128.py)

The 128 rotations of each word span an ideal. Their respective indices in the full challenge ideal have 142 bits for the 2013 SVP word and 182 bits for Deng’s word. The indices have gcd one, so the two sets of rotations together generate the full ideal. The verifier checks both indices by taking exact polynomial resultants. [Generator-span receipt](rank128.json)

### Deng’s rotation sublattices

Write Deng’s word as a polynomial $x$ modulo $X^{128}+1$. Taking its 128 negacyclic rotations with both signs gives 256 distinct words. The following two searches use Deng’s squared cap 14,303,762.

| Lattice searched | Index in the official ideal | Nodes | Verified signed words | Wall time |
|---|---:|---:|---:|---:|
| Integer span of the 128 rotations of \(x\) | \(4pq\) | 595,134 | 256, complete | 4.677 s |
| Same span enlarged by its entire power-of-two index | \(pq\) | 1,621,183 | 256, complete | 5.404 s |

Here \(p\) and \(q\) are 61-bit and 119-bit primes. Their exact values are in the measurement record. The second lattice includes the half-sum of the even rotations and the half-sum of the odd rotations. The two integer rows reduce the index by four. Both searches returned exactly the same 256 physical vectors, all of squared norm 14,303,762. The wall times include constructing the search form, the traversal and original-coordinate checks. A fresh run of the public driver reproduced both node counts and both coordinate sets in 3.531 s and 6.236 s respectively. [Measurement record](rank128.json)

### Full-ideal searches

At Deng’s squared cap, the first trial used FLINT LLL on the official HNF (166.108 s), followed by fplll BKZ-32 with a two-tour limit (26.870 s). For the second, the generator matrix began with Deng's 128 rotations followed by that full basis. A further LLL step gave a full basis containing 41 of the rotations (20.440 s). Both matrices pass the original HNF membership and determinant checks. Each full-ideal traversal received 1,200 s at the same squared cap. [BKZ-32 basis](rank128.bkz32.gz) · [Rotation-aware basis](rank128.rotation-lll.gz)

On the original ideal the first traversal visited 212,156,416 nodes in 1,201.174 s process wall and emitted only zero. The rotation-aware traversal visited 229,142,528 nodes in 1,200.745 s and emitted 98 signed vectors, all rotations of Deng’s word. Both stopped at the wall limit. The 2013 SVP-hall submission is a verified shorter word which neither traversal reached. [Full-ideal trial records](rank128.json)

At the 2013 submission’s smaller squared cap of 8,757,825, the third full-ideal search used an index-one basis containing 55 of that word’s rotations. Preparing and checking the basis took 4.756 s. A certified Fourier bound let the tree restrict the last 61 Gram–Schmidt directions to squared radius 7,983,634 while preserving a representative of every qualifying rotation orbit. The tree visited **1,791,864,832 nodes** and reached 57 leaves including zero. It recovered 112 signed words directly. Expanding their rotations produced **256 distinct words, exactly one orbit**, the 2013 submission’s. Each coordinate vector passed a separate original HNF and squared-norm check. The search stopped at its 1,800 s limit (1,800.393 s process wall, 266.838 s CPU, 1,801.730 s including the tree driver). The shortest length in the full ideal remains open. [Full basis](rank128.svp-lll.gz) · [Measured counts](rank128.json)

The class calculation on the original ideal gives a squared-minimum lower bound of **1,237,532**. A complete [real-profile exclusion](profiles/README.md) raises the lower bound to **2,000,001**. Repricing the original degree-64 geometry and two earlier archives through cap 2,090,000 gave 7,726,839 proposals, including 1,236,272 fresh strict exclusions. The independent traversal closed empty, giving **2,090,001** on the full ideal. [Terminal audit record](whole-ideal-dec16-1324.json) The verified 2013 SVP word gives the upper bound **8,757,825**. [Arithmetic verifier](rank128_class.py) · [Class transcript](rank128-class.json)

The current full-ideal squared-minimum intervals are **[2,304,501, 8,757,825]** on seed zero and **[2,129,501, 13,293,838]** on seed one. The lower endpoints come from independently replayed exclusions through 2,304,500 and 2,129,500. The seed-zero upper is the signed 2013 submission. A separate check reconstructed the newer seed-one word in the original HNF with first basis coefficient −1. Its signed text has SHA-256 `c5d190043d36e8964348d5096e0d6437df02aabd691e916c2355727cc80817e8`. The record identifies the two lower-bound receipts and the signed-word check by their full hashes. [Current intervals and receipt digests](whole-ideal-current.json)

The public full-basis replay independently reproduces the preceding intervals **[2,200,001, 8,757,825]** and **[2,000,001, 14,426,709]** with its supplied bases, trees and signed witnesses. An earlier seed-zero check excluded every word through 2,165,000 in 1,812,787,409 visits, and a seed-one relative-norm check closed through 1,765,000. The later exclusion inputs and the 13,293,838 vector file are outside this replay package. [Public full-basis replays](rank128-window/README.md) · [Historical signed inputs](attained-words-dec16/README.md)

## Replay

Run from this directory with python-flint, FLINT, a C compiler and a C++17 compiler. The first command locates both dated submissions in their respective official standings, downloads the HNF and checks both words. For local copies, pass the ZIP with `--archive` and the Approx-SVP and SVP pages with `--solution-html` and `--svp-solution-html`.

```sh
python3 rank128.py /tmp/darmstadt128 --verify-span
cc -O2 -std=c11 bounded_form.c $(pkg-config --cflags --libs flint) -o /tmp/bounded-form
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined bounded_tree.cpp -o /tmp/bounded-tree
I=/tmp/darmstadt128/ideallatticedim128index256seed0.txt
Q=14303762
python3 bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap "$Q" --seconds 1200 \
    --words /tmp/darmstadt128 --grades "$Q" --window 128 > /tmp/darmstadt128/principal.json
python3 bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap "$Q" --seconds 300 \
    --words /tmp/darmstadt128 --grades "$Q" --window 128 --saturate-two > /tmp/darmstadt128/dyadic.json
python3 bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap "$Q" --seconds 1200 \
    --basis rank128.bkz32.gz > /tmp/darmstadt128/full.json
python3 bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap "$Q" --seconds 1200 \
    --basis rank128.rotation-lll.gz > /tmp/darmstadt128/rotation-full.json
python3 bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap 8757825 --seconds 1800 \
    --basis rank128.svp-lll.gz --orbit-suffix > /tmp/darmstadt128/svp-orbit.json
```

The last three commands begin with archived full bases. The driver checks each against the HNF and rebuilds the exact descriptor used in the measured trial. A completed tree certifies the entire closed ball. For a timed-out traversal, `verified_words` contains the validated hits and their opposites. In orbit mode it also includes every negacyclic rotation of those hits. The number found before the time limit can differ across machines. [Shared integer-tree driver](bounded_tree.py)


### The four-factor enlargement of the 2013 word’s ideal

Let $x$ be the 2013 word of squared length 8,757,825. Enlarging $xR$ by its selected factors above 257 (two distinct roots), 149,249 and 8,784,641 gives a full-rank ideal $J$ of residual prime index 47,912,896,366,045,769,656,633,601 in the challenge ideal. The entire shell of $J$ consists of the 256 signed rotations of $x$. Every intermediate additive lattice between $xR$ and $J$ inherits that minimum and shell. There are 1,040 such lattices including the endpoints, of which 16 are ideals.

The completed calculation covered 170 triples. The last 16 required 316 disjoint searches, 67,602,990,587 nodes and 2,415.63 kernel CPU seconds. A separate portable reader verifies the original HNF, the two indices and both search bounds. Its measured replays cover a 4,530,791-node partition and a planted nonzero partition. The complete independent traversal is available as a separate command. [Certificate, proof and reproduction](four-factor-shell/README.md)
