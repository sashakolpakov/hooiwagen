# Centered + live prime phase, tightened caps (22 Dec 2026)

Variant from `small-carries` centered-metric paragraph and `tensors-and-torsors` §8:
on prime/twice-prime conductors the centered embedding is isometric to the
physical metric, so search in centered coordinates with live phase grading
(`--metric centered --live-prime-phase`). To force a search past the first
in-band word, the Approx cap was tightened to incumbent − 1
(`--approx-q-max`). Same schedule as the behind-leader physical runs otherwise:
`--gmp-rows --wide-search --widths 30 42 54 --tours 3 --nodes 1000000`,
approx hall only. All `best_phase` words are `Basis.verify`-checked by
`read_phases` in the pipeline.

| Input | Conductor | Tightened cap | Centered best_phase q | Physical incumbent q | Verdict |
|---|---|---:|---:|---:|---|
| 226-454-0 | 2·227 | 664,004,987 (own entry −1) | 928,765,512 | 787,056,885 | centered worse |
| 222-446-0 | 2·223 | 508,773,448 (own entry −1) | **636,335,515** | 702,713,995 | centered better, still above cap |
| 228-458-0 | 2·229 | 598,674,447 (HexStellar −1) | 979,772,128 | 797,109,741 | centered worse |
| 238-478-0 | 2·239 | 648,771,675 (HexStellar −1) | 1,287,188,984 | 1,006,021,240 | centered worse |

Outcomes: `completed finite schedule`, no qualifier under the tightened caps
(walls 500–637 s). Dimension leaders remain far below all four
(226: 319,080,093; 222: 335,535,512; 228: 598,674,448 is the HexStellar entry
above; 238: 648,771,676 HexStellar).

## Retained rule

Centered+live is **not** a default win at this schedule (1 win in 4, and that
win still misses its cap). It joins tower-order and block-widths as a
try-both variant: run physical and centered, keep the smaller verified `q`.
The 222-446-0 centered word (`q=636,335,515`, in `/tmp/centered2-222-446-0/result.json`
on the remote host, `best_phase.word`) improves Hooiwagen's same-input search
incumbent (702,713,995) but not the existing public entry on that input
(508,773,449).

## Vacancy fills running

Smallest vacant listed Approx-SVP dimensions (registry: `public_q IS NULL`,
rank ≥150) are 442+ (138 dimensions). Running 22 Dec, fixtures copied from
local `inputs/` by registry sha:

- `442-443-0` (prime conductor 443), physical, `--widths 30 42 54 --tours 3
  --nodes 1000000 --seconds 1200`, output `/tmp/vac-442-443-0` (remote).
- `448-449-0` (prime conductor 449), centered+live, same schedule,
  output `/tmp/vac-448-449-0` (remote).

Any verified qualifier below the organizer Approx cutoff fills the vacancy.
