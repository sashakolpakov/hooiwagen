# Scalar windows on the two rank-512 Darmstadt inputs

On each original input, a specified interval in an additive cyclic quotient permits a complete physical search at the stated radius. An occupied interval is side information. Locating one that contains a new qualifying word remains open.

| Official seed | Squared Approx board | Base / dilated quotient bits | Dilated multiplier | Packing squared radius |
|---:|---:|---:|---:|---:|
| 0 | 274,772,303,847 | 4,568 / 6,616 | 16−X | 59,538,486 |
| 1 | 274,583,112,094 | 4,677 / 6,213 | 8−X | 59,497,492 |

**At the board**, one undilated scalar label can return exactly four original words at a specified integral target on seed zero. On seed one the maximum for a single label over all real or integral targets is exactly three. The first two shells give the sharp three- and four-word thresholds on seed one. [Proof, targets and signed results](lists/README.md)

With the periods in the table, any ball at the board contains at most one word in an interval of half-width 2⁶⁴. The quotient orders grow by factors 16⁵¹²+1 and 8⁵¹²+1. Any two words in the same ball have squared separation at most four times the board. A complete search on 66 reciprocal coordinates and twice the scalar half-width forces their difference to be zero.

At the origin, rounding each known label to a multiple of 2⁶⁵ supplied enough information to recover eight archived words on seed zero and five on seed one through four times the board. Each returned signed array matched the archive and exceeded the board threshold. Two comparison intervals per seed were empty. The original batches took 15.18 and 10.99 CPU seconds including setup and controls, after kernel compilation and acquisition of the label prefixes. A clean replay of all 17 reads took 40.87 CPU seconds including compilation. [Timing receipts](board-results.json)

A separate split-prime check gives a 5,121-bit cyclic quotient on each input. A uniformly sampled unit stride has probability greater than 1−2⁻¹²⁸ of giving uniqueness for **every interval of half-width 2¹⁰⁶⁹ and every ball at the board simultaneously**. Decoding at that width and acquiring an occupied interval remain open. [Counting proof and verifier](strides.md)

**At the packing radius** the undilated chart covers windows of half-width 2²⁵⁶. After setup, the exact triangular bounds allow at most 60,949 and 7,194 visits per query. Doubling the length radius and scalar half-width certifies uniqueness for every center. The packing values come from the existing [rank-wise volume bound](../cumulative-packing/volume_radial.md). See [the checker](packing/verify.py) for the smaller 64-coordinate comparison, physical endpoint controls and exact visit computation.

From this directory in the benchmark collection, run the following commands. Python needs NumPy, python-flint and threadpoolctl. The board checker also uses a C++17 compiler named c++ and the existing rank256-enlargement affine walker.

```sh
python3 -B verify-board.py
python3 -B packing/verify.py ..
python3 -B lists/verify.py
python3 -B verify-strides.py
```

When the supplement is outside the collection, pass the benchmarks directory to `verify-board.py --benchmarks DIR` and `packing/verify.py DIR`. Add `--include-words` to the board command to emit the complete signed arrays. The existing public files supply both organizer inputs and three of the four original signed generators. The fixture supplies the held-out partner and rounded origin requests, with exact outputs pinned by signed hashes. All arithmetic and searches run offline.
