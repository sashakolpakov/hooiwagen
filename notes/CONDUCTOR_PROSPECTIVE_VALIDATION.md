# Prospective conductor-line validation

Two predeclared degree-64 tests reached **zero four-anchor activations**. The first returned a minimum on all eight inputs, seven on single-anchor lines and one on a pure lower-field axis reached by the pair stage. In the second, no input met the activation rule before the fixed 48-prime cutoff. These results verify the earlier stages on fresh inputs. The fraction of four-anchor activations that recover a true minimum remains unmeasured by these tests. [Shared exact replay](../code/experiments/conductor_prospective_validation.py) · [Two-anchor construction](TWO_ANCHOR_SUBLINE_RENEWAL.md) · [Four-anchor construction and original experiment](FOUR_ANCHOR_SUBLINE_SEARCH.md)

## First eight primes above 78977

Before inspecting outcomes, we fixed the next eight primes congruent to one modulo 128, each prime's least positive order-128 root, the original energy-six anchor pool, and the stage order. The replay prices every single line through five, then counts the original shell independently to identify the first occupied grade. This count supplies no physical word. A single-line miss advances to every regular ordered-pair line at that grade. A miss on both stages would advance to the four-distinct-anchor test. An orbit comprises the 128 signed rotations of an original word.

| Prime | Root | Anchors | Minimum | Minimum orbits | Single anchors with hits | Orbits from singles | Regular ordered pairs tested | Pairs with hits | Orbits from pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 79873 | 2536 | 121 | 4 | 2 | 2 | 2 | 0 | 0 | 0 |
| 80513 | 649 | 129 | 5 | 25 | 3 | 3 | 0 | 0 | 0 |
| 80897 | 760 | 110 | 5 | 24 | 1 | 1 | 0 | 0 | 0 |
| 81281 | 12 | 106 | 4 | 1 | 0 | 0 | 11126 | 245 | 1 |
| 81409 | 576 | 122 | 4 | 1 | 3 | 1 | 0 | 0 | 0 |
| 82561 | 713 | 109 | 4 | 1 | 2 | 1 | 0 | 0 | 0 |
| 83969 | 640 | 95 | 4 | 1 | 1 | 1 | 0 | 0 | 0 |
| 84481 | 2039 | 105 | 4 | 2 | 1 | 1 | 0 | 0 | 0 |

The single-line stage issued 121,992 grade-specific auxiliary lookups across the eight primes. At 81281 all 11,236 ordered pairs were considered. The 11,126 regular pairs required 726,231 more lookups and 250 exact line reconstructions. The even axis contains 64 words of energy four, and their signed rotations account for the entire shortest shell on that input. The 245 successful pairs reach the same orbit.

## First eligible input among 48 primes above 84481

Before this second scan began, we fixed the following rule. Process the next 48 primes congruent to one modulo 128 in increasing order, again using the least positive order-128 root. Count each original shell through five. Only minimum-five inputs continue. Count the even-axis minimum words from modular sum multiplicities without reconstructing them. If there are none, test all original single-anchor lines, and proceed to the fixed ordered-pair menu only if every single line misses. At the first failure of both menus, run the full disjoint four-anchor sieve and exact finalist once and stop, whatever its outcome. If there is no such input, stop at 48.

The scan stopped at prime 119297. Of the 48 inputs, 26 had minimum four. Seventeen of the 22 minimum-five inputs had an even-axis minimum. The remaining five had single-line hits at primes 88321, 103681, 105601, 118273 and 119297. The five single menus comprised 426 native anchors. No ordered-pair or four-anchor test was called. Only numerical counts and gate outcomes passed between the selection stages.

<details>
<summary>Complete 48-prime gate log</summary>

The shell columns count original words. A dash records a stage skipped after a previous gate. All 48 counts at energies one, two and three were zero.

| Trial | Prime | Root | Shell 4 | Shell 5 | Even-axis words | Singles tested | Singles with a hit |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 84737 | 98 | 128 | 2816 | — | — | — |
| 2 | 85121 | 3916 | 128 | 2304 | — | — | — |
| 3 | 85889 | 57 | 256 | 2688 | — | — | — |
| 4 | 86017 | 530 | 128 | 3072 | — | — | — |
| 5 | 87041 | 93 | 0 | 2816 | 128 | — | — |
| 6 | 87553 | 19 | 128 | 3328 | — | — | — |
| 7 | 88321 | 1459 | 0 | 2560 | 0 | 105 | 1 |
| 8 | 91009 | 660 | 128 | 2176 | — | — | — |
| 9 | 91393 | 234 | 256 | 2304 | — | — | — |
| 10 | 92033 | 1623 | 0 | 2560 | 192 | — | — |
| 11 | 92801 | 4259 | 128 | 1792 | — | — | — |
| 12 | 94849 | 287 | 384 | 1920 | — | — | — |
| 13 | 95233 | 2498 | 384 | 3968 | — | — | — |
| 14 | 95617 | 387 | 128 | 2560 | — | — | — |
| 15 | 95873 | 4647 | 0 | 2944 | 64 | — | — |
| 16 | 96001 | 1295 | 128 | 1792 | — | — | — |
| 17 | 96769 | 169 | 128 | 1920 | — | — | — |
| 18 | 98561 | 2092 | 128 | 2432 | — | — | — |
| 19 | 98689 | 570 | 128 | 3072 | — | — | — |
| 20 | 99713 | 3476 | 128 | 3328 | — | — | — |
| 21 | 100609 | 2028 | 256 | 2432 | — | — | — |
| 22 | 101377 | 334 | 0 | 2304 | 64 | — | — |
| 23 | 102913 | 673 | 0 | 2432 | 64 | — | — |
| 24 | 103553 | 2892 | 0 | 2688 | 64 | — | — |
| 25 | 103681 | 1058 | 0 | 1792 | 0 | 101 | 1 |
| 26 | 105601 | 151 | 0 | 2176 | 0 | 76 | 2 |
| 27 | 106753 | 403 | 0 | 2176 | 64 | — | — |
| 28 | 107137 | 1639 | 128 | 2176 | — | — | — |
| 29 | 107777 | 167 | 384 | 1280 | — | — | — |
| 30 | 108161 | 1054 | 256 | 2176 | — | — | — |
| 31 | 108289 | 1197 | 0 | 1536 | 64 | — | — |
| 32 | 108929 | 1664 | 256 | 2176 | — | — | — |
| 33 | 109313 | 2577 | 0 | 2304 | 64 | — | — |
| 34 | 109441 | 756 | 128 | 2688 | — | — | — |
| 35 | 110849 | 1416 | 0 | 2688 | 256 | — | — |
| 36 | 110977 | 3117 | 0 | 1920 | 64 | — | — |
| 37 | 112129 | 714 | 128 | 2560 | — | — | — |
| 38 | 113153 | 3025 | 0 | 2432 | 128 | — | — |
| 39 | 113537 | 3806 | 128 | 2304 | — | — | — |
| 40 | 113921 | 1744 | 0 | 2432 | 64 | — | — |
| 41 | 114689 | 1090 | 0 | 2048 | 64 | — | — |
| 42 | 115201 | 709 | 128 | 2688 | — | — | — |
| 43 | 116993 | 3150 | 128 | 1152 | — | — | — |
| 44 | 117889 | 1360 | 0 | 2304 | 128 | — | — |
| 45 | 118273 | 460 | 0 | 2432 | 0 | 74 | 2 |
| 46 | 118529 | 1820 | 0 | 1408 | 64 | — | — |
| 47 | 118913 | 310 | 0 | 2176 | 64 | — | — |
| 48 | 119297 | 743 | 0 | 1152 | 0 | 70 | 2 |

</details>

Both protocols use the same ambient auxiliary residue filter, built once from 617,152 nonzero half-words through energy four. Each invoked native anchor search scans 575,424 half-words of energy four. Line membership, complementary integral coefficients and original energy are verified exactly after the modular filter. The replay prints the actual lookups on each activated stage.

Run `python3 experiments/conductor_prospective_validation.py` with python-flint and NumPy installed. It recomputes the prime/root rule and checks every first-panel row and a digest of the complete second transcript.
