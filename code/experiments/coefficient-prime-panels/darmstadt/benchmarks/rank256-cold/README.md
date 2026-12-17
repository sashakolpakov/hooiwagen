# Rank 256 from the original Darmstadt HNF

On three conductor-512 inputs, replacing a budgeted whole-basis BKZ pass with overlapping 128-row panels reduced the squared length returned by the same stock readout by **55.88%, 57.38%, and 50.41%**. Seed two was a held-out repeat of the panel schedule; its whole-basis comparator was added after the panel result. Two later conductor-512 runs reached **301,185,348** and **284,528,569**. A corrected combination from the seed-zero stock database then reached **299,135,891**, a further 0.68% decrease. Each score is an attained upper bound for its own input. The organizer listed the seed-one word of squared norm 284,528,569 on 17 December 2026. [Published entries](../standings/README.md)

The 256-dimensional conductor-257 benchmark has a different HNF and a coefficient norm that varies under rotation. The strongest completed run in this package gave **340,041,388** as emitted and **338,906,332** after selecting its best origin. Christopher Smith’s 15 December 2026 entry on the same input has squared length **553,118,577**, or **552,357,480** at its best origin. The organizer reports **8 seconds** for Smith. Our 160-row centered run took **581.46 recorded CPU seconds**, including its paid preparation. The results support a quality comparison; machines and timing definitions differ. [Smith’s signed vector in the fixture archive](fixtures.tar.gz) · [Organizer standings](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php)

## Matched reductions on the conductor-512 inputs

Both arms start from the same full direct-flatter checkpoint for a given seed. Both use a 120-CPU-second reduction allowance followed by the same ordinary BGJ1 schedule on the first 112 rows of the last retained full basis. Whole-basis BKZ uses conventional forward blocks at 192-bit precision. The panel workers applied 24, 24, and 23 updates before their limits; the whole workers saved checkpoints during their first tour. The strongest returns came from intermediate coefficient emissions.

| Seed | Direct flatter and stock, q / CPU s | Direct, whole BKZ and stock, q / CPU s | Direct, 128-row panels and stock, q / CPU s |
|---:|---:|---:|---:|
| 0 | 1,075,275,239 / 301.57 | 850,491,994 / 425.94 | **375,234,485 / 416.93** |
| 1 | 1,062,417,841 / 288.19 | 943,881,438 / 419.08 | **402,325,414 / 408.21** |
| 2 | 1,011,763,562 / 305.20 | 899,518,258 / 415.26 | **446,036,082 / 421.63** |

The reported CPU totals include the shared direct initialization, the selected reduction, stock packet setup, native stock process, and signed readout. On seed two the panel arm spent 6.38 CPU seconds more than the whole arm. All six matched stock processes completed and scanned a terminal database of 65,536 rows each. Terminal-only panel grades were 423,078,603, 425,360,220, and 479,998,792. Input acquisition, unsampled interpreter overhead, optional stock diagnostics and the independent certificate checks have separate costs.

### 160- and 192-row continuations

| Seed | 160-row continuation q / required CPU s | 192-row continuation q / required CPU s | 192-row terminal winner | Native interval containing the eventual 192-row winner (CPU s) |
|---:|---:|---:|---:|---:|
| 0 | 307,135,829 / 573.11 | **301,185,348 / 739.31** | 325,734,088 | 16.80–39.11 |
| 1 | 331,924,296 / 577.25 | **284,528,569 / 749.17** | 345,199,149 | 45.47–63.20 |

The 160- and 192-row stages were successive follow-ups chosen after observing the preceding pair of results. The 160-row workers applied seven updates per input and reached a 150-second CPU limit. The seed-one 160-row stock read reached its 85-second native allowance; its 18 intermediate returns include the winner, and it supplied no terminal database. Both 192-row workers reached their 180-second limits after three applied updates. Both ensuing native stock processes completed. Including three earlier diagnostic stock reads gives 974.58 / 968.69 CPU seconds through the final 192-row readout.

### Two signed stock rows and a 40-coordinate correction

The two source rows in each winning recipe come from the final 192-stage database. Each row supplies 80 signed tail coefficients. The verifier reconstructs the first 32 by exact rational nearest-plane rounding, combines the two 112-coefficient rows, and reproduces all 40 integer correction decisions. It expands the resulting word in the original coefficient basis and verifies its HNF membership.

| Seed | Prior deep output | Best direct pair | Best corrected pair | Direct / corrected GPU s | Retained across deep and corrected reads |
|---:|---:|---:|---:|---:|---:|
| 0 | 301,185,348 | 356,538,037 | **299,135,891** | 0.901 / 30.938 | **299,135,891** |
| 1 | **284,528,569** | 329,495,859 | 293,526,103 | 0.834 / 32.045 | **284,528,569** |

Each scan priced 4,294,901,760 signed recipes from the same 65,536-row bank. The seed-zero corrected winner uses rows 19,808 and 26,996 with a minus sign. Their uncorrected squared length is 1,785,024,371; the 40-coordinate correction has ℓ₁ norm 18. The corrected scans ran on an Apple M5 after database re-emission costing 60.52 / 72.89 native CPU seconds plus 0.01 CPU seconds for setup per input. The corrected dispatch wall times were 34.77 / 35.73 seconds. Host parent CPU was 0.83 / 0.92 seconds, including preparation, with separate dispatch-process CPU of 1.16 / 1.50 seconds. The supplied winning-row evidence lets a reader check both positive recipes using ordinary Python. The full-bank counts, GPU timings, full raw bank digest and selection of the best screened pair are acquisition records. A separate projected-only count admitted nearly every recipe; it established neither an unrestricted closest-vector result nor global optimality.

The public same-input conductor-512 seed-zero comparator is Niharika Gauraha’s 15 December 2026 entry of squared norm 601,161,490. The corrected primary word is 50.24% lower in squared length and 29.46% shorter in Euclidean length. [Gauraha’s signed vector in the fixture archive](fixtures.tar.gz) · [Organizer standings](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php)

## Conductor 257, seed zero

All entries use the organizer's original power-basis metric for their reported grade. Each arrow shows the raw channel minimum and the minimum over all 257 cyclic origins in that channel. For these frozen records the raw source of the best origin also attains the recorded raw channel minimum. The centered acquisition metric removes the mean of the padded 257-vector before sampling. Its parallel ordinary-head and measured-head channels agree in grade at both stages; the replay retains all four individual channel records for each centered run.

| Reduction and stock reading | Intermediate, raw → best origin | Terminal, raw → best origin | Required CPU s |
|---|---:|---:|---:|
| Direct / ordinary | 1,111,203,427 → 1,110,929,658 | 1,184,640,104 → 1,179,912,584 | 316.64 |
| Direct + whole BKZ / ordinary | 872,292,073 → 862,855,048 | 872,292,073 → 862,855,048 | 436.05 |
| 128-row / ordinary | 395,797,097 → 384,972,892 | 486,377,416 → 480,567,601 | 429.30 |
| 128-row / centered | 396,923,362 → 381,504,574 | 486,221,686 → 484,957,974 | 422.36 |
| 160-row / ordinary | 365,715,244 → 365,352,496 | 391,841,218 → 391,698,623 | 585.73 |
| 160-row / centered | **340,041,388 → 338,906,332** | 395,799,200 → 392,098,373 | **581.46** |

The common direct initialization took 237.46 CPU seconds, and total basis preparation through the 128-row checkpoint took 358.20 CPU seconds. The 160-row stage starts from that checkpoint and brings total basis preparation to 508.87 CPU seconds. Its ordinary and centered native stocks took 76.29 and 71.47 CPU seconds, with observer-parent costs of 0.58 and 1.12 seconds. The recorded branch totals count the native stock process and the complete observer-parent clock, which includes packet preparation, head readout and orbit pricing. The replay binds that clock separately from the narrower stock wrapper. On the narrow ordinary frame, the first emission below Smith’s best-oriented grade fell between 0.00919 and 0.156206 native CPU seconds after the 358.20-second preparation. On the wide centered frame the eventual winner appeared between 61.0402 and 71.4469 native CPU seconds, at most 580.34 charged preparation-plus-packet-plus-native seconds. Smith’s published 8-second entry has no matching timing breakdown. The minimum-oriented comparison gives a 38.64% decrease in squared length and a 21.67% decrease in Euclidean length. The signed vectors occupy different orbits because their orbit minima differ.

## Offline verification

Place the files in one directory, then run the integrity check and witness replay. The default checker uses only the Python 3 standard library. The optional determinant check uses python-flint to confirm that every packaged 256-row frame generates the full organizer ideal.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B verify.py --determinants
```

Four specifications regenerate the exact text and SHA-256 of the complete organizer HNFs. Each distinct frame occurs once. The checker authenticates every frame row and signed winner, replays all stored native coefficient emissions, verifies the input-specific strict Approx thresholds, and recomputes every origin of Smith’s vector. The retained terminal winners and their signed coefficients are repriced directly. Replaying the original reductions, complete terminal databases and billions of GPU decisions requires the acquisition software and full banks. Direct source timings, exit statuses, original frame digests and stage boundaries are preserved in the compressed records. [Fixture archive](fixtures.tar.gz) · [Portable verifier](verify.py) · [Full-determinant replay](replay.json)

The signed vectors and clock components can also be read directly from the interoperable JSON inside the archive. For example, this extracts the conductor-512 seed-zero corrected-pair winner in organizer coordinate order.

```sh
python3 - <<'PY'
import json
import tarfile
with tarfile.open("fixtures.tar.gz") as archive:
    records = json.load(archive.extractfile("records.json"))
case = next(r for r in records["pairs"] if r["fixture"] == "512-0")
word = case["methods"]["greedy"]["record"]
print(word["q"], word["word"])
PY
```

For a reader who holds the two 10,485,760-byte stock exports, `python3 -B check_banks.py seed0.raw seed1.raw` also authenticates both complete bank digests and unpacks the two literal 80-coefficient records at each saved pair’s byte offsets. The included [indexed-source receipt](source-rows.json) records the successful check on the original exports. The default replay uses the extracted records carried in the bundle.

The clean-directory Python run replayed 348 intermediate emissions and every saved terminal channel in 49.38 CPU seconds (168.57 seconds elapsed). Recomputing all 17 full determinants took 53.50 CPU seconds for the complete replay (183.44 elapsed). These are validation costs on the shared host. [Replay timing receipt](replay-costs.json)
