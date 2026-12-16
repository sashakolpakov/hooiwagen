# Scalar windows on the two rank-512 Darmstadt inputs

On each original input, a specified interval in an additive cyclic quotient permits a complete physical search at the stated radius. An occupied interval is side information. Locating one that contains a new qualifying word remains open.

| Official seed | Squared Approx board | Base / dilated quotient bits | Dilated multiplier | Packing squared radius |
|---:|---:|---:|---:|---:|
| 0 | 274,772,303,847 | 4,568 / 6,616 | 16−X | 59,538,486 |
| 1 | 274,583,112,094 | 4,677 / 6,213 | 8−X | 59,497,492 |

**At the board** the dilated chart has at most one original word in any ball of the indicated squared radius and any scalar interval of half-width 2⁶⁴. In each undilated chart, zero and the period are counterexamples to that assertion at their rounded midpoint. Their respective squared distances are 122,495,676,241 and 122,495,895,240 for seed zero, and 143,980,491,964 and 143,981,015,171 for seed one.

The verifier reconstructs the organizer HNFs and proves from the additive orders and norms that each new chart still presents the entire original ideal. The enlarged quotient orders cost the factors 16⁵¹²+1 and 8⁵¹²+1. For a difference of two candidate words, 66 coefficients of the reciprocal multiplier provide a certified lower quadratic form. A complete signed search through four times the board and twice the scalar half-width leaves only label zero. In that label, an exact bound on the reciprocal's coefficient norm forces a zero physical difference.

**With supplied origin labels** the checker also recovers eight previously attained signed words on seed zero and five on seed one, at a readout cap of four times the board. The supplied center for each query is its known label rounded to a multiple of 2⁶⁵. The reader receives neither the low bits nor the signed word. It uses the scalar interval and its physical cap for the search. It compares reconstructed grades and signed SHA-256 checksums only after the search and verifies organizer membership. Two deterministic comparison intervals per seed return empty. The returned arrays matched the archived originals coefficient by coefficient. None of the 13 qualifies for its Approx board. A clean replay with signed output took 40.87 CPU seconds and 46.06 wall seconds for both seeds, including compilation and all 17 reads after interpreter imports. [Timing receipts](board-results.json)

The original reader used 15.18 and 10.99 CPU seconds for the two batches, including one setup and two blind controls per input. The clock started after interpreter imports and kernel compilation. The signed inputs had already been acquired and their scalar prefixes prepared. On each seed every returned word exceeded the organizer threshold.

**At the packing radius** the undilated chart covers windows of half-width 2²⁵⁶. After setup, the exact triangular bounds allow at most 60,949 and 7,194 visits per query. Doubling the length radius and scalar half-width certifies uniqueness for every center. The packing values come from the existing [rank-wise volume bound](../cumulative-packing/volume_radial.md). See [the checker](packing/verify.py) for the smaller 64-coordinate comparison, physical endpoint controls and exact visit computation.

From this directory in the benchmark collection, run the following commands. Python needs NumPy, python-flint and threadpoolctl. The board checker also uses a C++17 compiler named c++ and the existing rank256-enlargement affine walker.

```sh
python3 -B verify-board.py
python3 -B packing/verify.py ..
```

When the supplement is outside the collection, pass the benchmarks directory to `verify-board.py --benchmarks DIR` and `packing/verify.py DIR`. Add `--include-words` to the board command to emit the complete signed arrays. The existing public files supply both organizer inputs and three of the four original signed generators. The fixture supplies the held-out partner and rounded origin requests, with exact outputs pinned by signed hashes. All arithmetic and searches run offline.
