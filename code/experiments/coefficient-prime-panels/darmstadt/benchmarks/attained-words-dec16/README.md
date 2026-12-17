# Signed vectors in the original Darmstadt ideals

The coefficient of X^j is entry j of each vector, starting at zero. All squared lengths use the ordinary Euclidean metric on those integer coefficients.

This table identifies the signed inputs for the section and timing experiments below. The rank-128 seed-one row includes the later signed upper bound. Subsequent searches also improved the attained lengths at ranks 256, 512 and 1,024. [Rank-128 intervals](../rank128-window/README.md) · [Rank-256 runs](../rank256-cold/README.md) · [Qualifying rank-512 words](../qualifying-generators/README.md) · [Rank-1,024 continuation](../projected-224/README.md)

| Rank | Seed | Verified squared length in this fixture |
|---:|---:|---:|
| 128 | 0 | 8,757,825 |
| 128 | 1 | 14,426,709 |
| 256 | 0 | 467,271,775 |
| 512 | 0 | 489,983,142,723 |
| 512 | 1 | 575,923,014,045 |
| 1,024 | 0 | 3,128,618,261,026,091,563,594 |
| 1,024 | 1 | 3,202,581,355,953,633,221,191 |

Run `python3 -B verify.py` in this directory with standard Python. The verifier reproduces every byte of each organizer HNF from its determinant and evaluation root, including the challenge parameters in the footer. It checks the SHA-256 digest, evaluates the signed word at that root modulo the determinant and recomputes the integer sum of squares. [Signed coordinates](words.json) · [Verifier](verify.py)

The rank-128 seed-zero length was already attained by Ishiguro, Kiyomoto, Miyake and Takagi in 2013. The seed-one word came from a stock sieve on a reduced basis of its own organizer ideal. At rank 256 the parent basis used Gauraha’s two listed words and two earlier project words. Its first 134 rows guaranteed a word through 542,253,163, below the incoming 546,724,354. Pumping took 190.04 CPU seconds (649.26 seconds wall). The original sieve emitted 467,271,775 by 62.77 further CPU seconds. Nine historical solver stages and the final sieve stage total 944.68–956.56 CPU seconds, excluding initial HNF reduction, public-word acquisition and portions of basis preparation and verification.

Replaying the same 112-row sieve from the pump checkpoint gave 563,430,105 after 16.29 CPU seconds (37.33 seconds wall), then 467,271,775 after 66.58 CPU seconds (129.77 seconds wall). All seven emissions and the final 65,536-entry database matched the archive. The best terminal entry was 571,210,900. Before pumping, the same sieve returned 546,724,354. That run took 60.78 CPU seconds in total. The two 112-dimensional spans intersect in dimension 90. In the common 134-row section the record needs 17 rows outside the original 112, and the old winner needs 21 outside the new 112. Exhausting rotations shows that neither 112-row window contains any orientation of the other winner. The ambient minimum remains open. Run `python3 -B verify-head-readout.py` to check the section, all signed rotations, the intermediate emissions and the two recorded terminal witnesses. [Physical frames and timing records](head-readout.json.gz) · [Head verifier](verify-head-readout.py) · [First two shells of the principal ideal and its enlargement](../rank256-record-shell/README.md)

A geometry-selected exchange of one row on the pumped section beat the public threshold after 6.66 sieve CPU seconds (10.02 seconds wall), following 1.74 CPU seconds of row selection. The exchanged sieve reached 531,445,611 in 67.24 CPU seconds. The same choice rule on the pre-pump frame missed the public threshold. Both pumped runs used the checkpoint and preparation time reported above. [Signed exchange word and principal-ideal verifier](../rank256-record-shell/README.md)

At rank 512 an earlier determinant test selected 146 rows on each seed. The pump and subsequent 112-row searches returned 631,389,422,083 and 667,156,072,266, above the unpumped stock results. On later 160-row sections, signed packing bounds guarantee squared lengths of **378,596,398,191 and 431,378,032,295**. The ordinary spherical-code bounds are 380,937,252,825 and 434,045,234,812. For seed one in boundary-first row order, the signed test first guarantees an improvement at rank 147, the ordinary code at 148 and Blichfeldt’s bound at 150. Full-prefix fplll runs on the unchanged 149- and 148-row prefixes visited 488,302,716 and 482,325,855 nodes in 12 solver CPU seconds per input. Both stopped before a complete leaf. [Earlier matched pump runs](rank512-repeat.json) · [Prefix determinants, signed bounds and verifier](prefix-codes/README.md)

On those 160-row bases, the same 64 tails per seed had no completion through the incoming record using the first 48 rows. Reversing the order after dual reduction cut the full elapsed time from **1.605 to 1.513 seconds** on seed zero and **2.274 to 1.427 seconds** on seed one. This includes transform acquisition, search and verification on the supplied bases and tails. The respective tree counts fell from 5,968,688 to 138,875 and from 26,401,890 to 179,163. On two further panels with a known positive, the original order hit its work limit. The new order completed all 64 labels on both seeds in 2.284 and 1.984 elapsed seconds. The source bases cost 960.60 and 959.79 CPU seconds and each projected stock schedule cost 45 CPU seconds per input. On the identical 64 targets, stock fplll 5.5.0 in proved-CVP mode completed 18 and 20 calls before the 35-CPU-second limits (44.04 and 40.47 seconds wall through readback). Each completed call certified the exact distance above the cutoff. [Matched head timings](head-timing/README.md) · [Stock CVP calls, signed outputs and verifier](stock-head-cvp/README.md)

### Held-out rank-512 pair search

On seeds four and five, we tested both relative signs of every pair in a 65,536-entry database per input, using the same 104-row basis prefix for both searches. Correcting the pair on its first 32 basis rows improved the least squared norm from 407,546,437,955,629 to **321,827,870,691,410** on seed four (21.03%) and from 285,241,591,875,959 to **241,790,865,849,547** on seed five (15.23%). On the same 104 rows, stock BGJ1 reached 502,930,114,707,320 and 362,569,477,131,301 under a 40-CPU-second limit. With a 90-CPU-second limit it reached **434,043,825,282,341** and **330,686,689,003,349**. The pair corrections improved on these longer stock runs by **25.85%** and **26.88%** in squared norm. On seeds four and five, respectively, **52 and 263 distinct corrected squared lengths** fell strictly below the 90-second stock winners. Of those, **17 and 13** also fell strictly below the best uncorrected pair on the same database. A separate nearest-plane read of all 715,056 saved database rows per seed gave 464,426,294,387,828 on seed four and matched the stock winner on seed five. A later ordinary BKZ-34 and stock sieve on different 112-row prefixes attained shorter words of 280,646,784,495,052 and 205,650,589,088,626.

| Measured stage | Seed 4 | Seed 5 |
|---|---:|---:|
| Source construction from the organizer HNF, CPU seconds | 207.93 | 213.41 |
| Stock under 40-second limit, child CPU seconds (wall seconds) | 40.05 (180.60) | 40.05 (204.09) |
| Stock under 90-second limit, child CPU seconds (wall seconds) | 90.12 (132.84) | 90.13 (133.06) |
| Readout of 23 stock snapshots after the longer run, CPU seconds | 4.17 | 4.19 |
| Database acquisition, child CPU seconds (wall seconds) | 52.26 (316.08) | 48.40 (235.11) |
| Direct pair scan, Apple M5 GPU seconds | 0.69 | 0.70 |
| Corrected pair scan, Apple M5 GPU seconds | 24.22 | 25.21 |
| Corrected phase with host setup and pricing, wall seconds | 28.06 | 29.19 |

For any integral head lattice $H$, a pair $u\pm v$ and every head correction lie in $(u\pm v)+H$. Including the uncorrected pair among the candidates guarantees a result at least as short as the best plain pair from the same bank. The two stock limits were tested at different times on a shared host. Run `python3 -B heldout-corrections/verify.py` to reconstruct both original HNFs and the winning signed words and to price every saved accepted coefficient row. Coverage of the 4,294,901,760 signed pair recipes per seed comes from the original GPU scan. [Cases and timings](heldout-corrections/cases.json.gz) · [Extended stock emissions, signed winners and clocks](heldout-corrections/stock-90.json.gz) · [Verifier](heldout-corrections/verify.py) · [Fixture checksums](heldout-corrections/SHA256SUMS)

## Comparing physical sieve outputs

Write the original word as $a+Xb$, with $Y=X^2$. We ran public G6K BGJ1 on the same 112 previously acquired rows of each input with the ordinary squared length $q$ and the two metrics $q\pm(2/3)\langle a,(1-Y)b\rangle$. We scored transient lifts and the terminal database in the original coefficient metric. On rank-512 seed zero the negative metric improved the previous 505,776,281,426 to **489,983,142,723** by 36.97 solver CPU seconds. Its terminal database gave 557,172,732,147. The positive and ordinary controls gave 537,471,919,105 and 559,173,978,399. The negative, positive and ordinary runs used 63.91, 70.22 and 69.15 solver CPU seconds. All three matched the prior 575,923,014,045 on seed one.

For each of the four rank-512 and rank-1,024 words in the first table, let $H$ be the integer span of the first 48 rows of its 112-row frame. Every signed rotation $w$ is the unique shortest vector of its translate $w+H$. A projection test settled 475 and 472 of the 512 rotations on seeds zero and one, and 1,011 and 1,002 of the 1,024 rotations. Exact affine searches settled the remaining 112 cases. Negation supplies the other sign. On each input the 64-row extension reached its five-million-visit limit. In both rank-512 frames, any nonzero word through the recorded length requires at least three of the last 64 coefficients, even with the first 48 free. This holds in the supplied coordinates and under the verified unimodular change of the last 64. [Proofs and offline verifiers](head48/README.md) · [Signed targets and basis fixtures](head48/fixtures.tar.gz)

The two rank-512 record words also give cyclic quotients of the full ideals. With a changed period, a specified interval of 2⁶⁵+1 scalar addresses admits at most one word in any ball at the organizer radius. The change costs 2,048 and 1,536 additional quotient bits. Supplying rounded addresses recovered all eight and five eligible archived words in the larger test balls at the origin. [Proof, timings and signed controls](../scalar512/README.md)

The previous rank-1,024 words had squared lengths 3,329,214,499,915,031,246,554 and 3,263,110,470,628,964,678,670 on seeds zero and one. We compared the positive then negative searches with two ordinary searches using different random seeds. Each run used the same 112-row frame for its input and retained 65,536 terminal entries. The table counts distinct original signed-rotation orbits attained through the indicated squared length over the completed runs. Each orbit contains 2,048 vectors. The complete population through these thresholds remains open.

| Seed | Common squared threshold | Orbits from two signed metrics | Orbits from two ordinary runs |
|---:|---:|---:|---:|
| 0 | 3,694,474,025,934,703,235,577 | 5 | 1 |
| 1 | 3,619,094,208,993,920,587,377 | 2 | 3 |

With the same 124.20 solver CPU seconds on seed zero, the signed sequence reached 3,486,971,101,087,924,585,924 and the ordinary sequence reached 3,694,474,025,934,703,235,577. Completing both signed runs took 150.47 seconds and gave the seed-zero word in the first table. On seed one, at 128.42 solver CPU seconds the signed sequence reached 3,512,516,529,849,975,332,166 and the ordinary sequence reached **3,202,581,355,953,633,221,191**. Completing the signed runs took 142.79 seconds and gave 3,253,837,356,857,256,063,003. The winning ordinary word appeared during sieving and was absent from its final database.

These clocks start with prepared frames and exclude setup and final verification. The equal-budget comparison uses completed runs. An earlier seed-one positive run separately consumed 85.45 CPU seconds before its guard stopped it. Earlier signed records and whole-ideal existence bounds are available separately. [Earlier signed records](../attained-words/README.md) · [Whole-ideal existence ceilings](../cumulative-packing/volume_radial.md)
