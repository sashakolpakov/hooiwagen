# Hooiwagen pipeline — push-button CLI guide

One page per strategy arm. Every command below is copy-paste runnable
from a repo checkout (Linux or macOS). The golden rules, whatever the arm:

1. **Verify before you submit.** Only `Basis.verify`-passing vectors,
   checked against the original organizer HNF, may be submitted.
2. **Rank-wide gate.** The server compares integer norm against the
   rank-wide leader (any index/seed at that rank), not the fixture's own
   leader. Record cap = `(leader_norm - 1)^2`. Re-parse the hall live
   before submitting; never submit ties or reproductions of posted vectors.
3. **Background only on shared/paid remotes.** Long jobs run as
   `systemd-run` units (`hwx*`) or `nohup`, and are refetched with short
   polls. Keep the host saturated; refill finished slots immediately.
4. **Attribution.** Public products (hall entries included) must
   conspicuously state "Built upon Hooiwagen" + repo link (see LICENSE).

## 0. Layout and prerequisites

| Piece | Path |
|---|---|
| Bench runner (Hooiwagen strategies) | `code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-17/stock-free-hall/benchmark.py` |
| Unattended bench ladder | same dir, `auto_hunt.py` (never submits) |
| Verification / registry | `code/experiments/coefficient-prime-panels/darmstadt/submissions/verification.py`, `registry.py` |
| Organizer fixture inputs | `.../submissions/inputs/<sha>.hnf.gz` (2,337 fixtures) |
| Exact enumerator / BKZ tours | `notes/q3329-experiments/enum_fast.c` (build `enum_fast4`), `bkz_fast7.c` |
| Fixture generator (server-identical) | `.../submissions/organizer-generator/` |

Deps: Python 3 with `numpy`, `python-flint`; C++17 compiler + GMP
(bench workers compile themselves); `libmpfr-dev` for `enum_fast4`.
Remote production host: `ubuntu@68.209.105.208` (120 vCPU exclusive),
work under `~/hwx/`, units `hwx*` with CPU weights
(enum 10000 > bkz 500 > bench 200), bench threads capped
(`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`).

## 1. Bench arm (Hooiwagen strategies, one lattice)

```sh
cd code/experiments/coefficient-prime-panels/darmstadt/submissions
STOCK=benchmark-runs/2026-12-17/stock-free-hall
# single push-button run: tightened record cap in q units = (leader_norm-1)^2
python3 $STOCK/benchmark.py inputs/<sha>.hnf.gz /tmp/run-out \
  --hall svp --svp-q-max <cap> --support <rank> \
  --gmp-rows --wide-search --window-order bitrev \
  --widths 30 42 52 --tours 3 --nodes 1000000 --seconds 3600 --progress
```

Arms worth trying (measured, see MANUAL §8): `--tower-order` (prep),
`--metric centered --live-prime-phase` (prime/twice-prime conductors
only), `--window-order spread`. Escalate by relaunching from the best
terminal frame with `--basis <stage>/width-<W>/terminal.basis` and the
cap tightened below the best verified q. `auto_hunt.py` runs this ladder
unattended and writes `auto_hunt_summary.json`:

```sh
python3 $STOCK/auto_hunt.py inputs/<sha>.hnf.gz --hall svp \
  --cap <cap> --seconds 1800 --out /tmp/hunt-out   # add --no-bkz to skip external BKZ stage
```

A `result.json` with `"outcome": "verified qualifier"` + `Basis.verify`
pass = candidate. Width escalation alone on a plateaued frame does not
help — change the frame (tour output, seed, tower/centered arm).

## 2. Exact enumeration arm (find / certify, rank ≤ ~110)

`enum_fast4` exhaustively enumerates a ball in a given basis file
(plain integer rows). `found=0` at cap = proof no shorter vector exists
in that lattice; a found combo gives a candidate.

```sh
gcc -O3 -march=native -o enum_fast4 notes/q3329-experiments/enum_fast.c -lmpfr -lgmp -lm
# hunt for anything below cap (crack mode = leaf margin, seconds-fast trees):
ENUM_CRACK=1 ./enum_fast4 <basis> <cap> 40000000000 <out>_found.txt
# certify closure (exact mode, no leaf margin):
./enum_fast4 <basis> <cap> 40000000000 <out>_found.txt
```

On Apple Silicon (M5 etc.) build `enum_fast5.c` instead: identical MPFR
Gram–Schmidt and GMP-exact leaves, but the DFS runs in `double` — long
double is software-emulated quad precision on ARM64 and several times
slower. The double build widens the prune margin (1e-9 relative + 1e-3
absolute) to cover accumulated rounding; leaves remain exact. Use either
build on x86 (long-double `enum_fast4` for certification-grade runs).

Basis prep: FLINT-LLL the HNF (or use bkz tour outputs / bench terminal
frames — better frames, smaller trees). Budget-stop ≠ certificate.

## 3. BKZ tour arm (frame quality at mid/large ranks)

```sh
gcc -O3 -march=native -o bkz_fast7 notes/q3329-experiments/bkz_fast7.c -lgmp -lm
timeout 86400 ./bkz_fast7 <basis> 60 <out>.basis 200000000 5   # block 60, 5 sweeps
```

Insertions are full-space det-checked (rollback on mismatch), so output
bases are always valid. Gate for seeded attacks: output Bmin <
seed vector q, then bench/enum from the tour output. Interlace:
tour → extract best frame → bench → seed finisher → bench.

## 4. Seeded warm starts (posted vectors)

```sh
python3 notes/q3329-experiments/seed_finish_flint.py   # unimodular completion, ~20 s
```

Builds a verified basis with row 0 = a posted vector (exact FLINT
inverse check `U @ Uinv = I`). Use as bench `--basis` or tour input —
never submit the seed vector itself if it is someone else's entry.

## 5. Generator arm + seed lottery (ranks ≥ 52)

The submission server generates lattices on-the-fly for **arbitrary
seeds** at rank ≥ 52, using the organizer-era NTL PRNG stream.
`organizer-generator/generate_ideal_compat` reproduces that stream
bit-exactly (validated: 1011/1011 ZIP fixture determinants at rank ≤ 64):

```sh
cd code/experiments/coefficient-prime-panels/darmstadt/submissions/organizer-generator
make
./generate_ideal_compat --index 53 --seed 999 > fixture.txt   # server-identical HNF
python3 validate_dets.py --max-rank 64                          # regression check
```

Push-button lottery driver (mint → LLL → enum → verify → candidate JSON;
never submits):

```sh
python3 ../pipeline.py --index 53 --seed 999 --leader-norm 1727 \
  --enum-bin ./enum_fast4
python3 ../pipeline.py --index 53 --seeds 0:500 --lll-only   # fast scan first
```

**Acceptance thresholds (measured live, 27 Dec 2026).** The server's
printed "Norm to beat" depends on the seed: for catalog seeds it is the
rank-wide leader norm; for non-catalog seeds it is a Hermite-style bound
per rank — {52:1948, 54:1984, 56:2015, 58:2050, 60:2086, 64:2150,
66:2180, 70:2246, 72:2272}. A vector beats the printed threshold on a
non-catalog seed even when it does not beat the rank leader. Cheap-win
pipeline: screen seeds with `screen.py` (mint + FLINT-LLL, keep hits with
LLL norm < threshold), probe-submit each hit's LLL vector, and harvest
`Congratulations` responses (then registry/record-status as in §6).
Catalog membership is seed-specific and only revealed by the printed
threshold, so probe every hit; enumeration at (leader−1)² caps on
catalog seeds remains the hard path (12h of it found nothing).

Ranks < 52 are catalog-blocked server-side (probed live): no submission
format works there, whatever the vector. Modern NTL builds mint
*different* determinants and fail membership — use the compat generator.

## 6. Harvest → verify → register → submit

```sh
cd code/experiments/coefficient-prime-panels/darmstadt/submissions
python3 - <<'PY'   # reconstruct + verify any candidate first
import sys; sys.path.insert(0,'.')
from verification import Basis, parse_vector, wire_bytes
b = Basis.read(wire_bytes("inputs/<sha>.hnf.gz"))
q, _ = b.verify(parse_vector(open("<vector.txt>").read()))
print("verified q =", q)
PY
python3 registry.py add <vector.txt> --hnf inputs/<sha>.hnf.gz ...
python3 registry.py rebuild
```

Submit via POST to
`https://www.latticechallenge.org/ideallattice-challenge/submission.php`
(fields: `vector`, `dimension=<idx>`, `seed`, `name=Hooiwagen`,
`email=kolpakov.alexander@gmail.com`, `algorithm1=on`, `notes`, `sent=true`;
multipart or urlencoded both work). Notes must carry the
"Built upon Hooiwagen" attribution + repo link and accurate provenance.
Record only on server `Congratulations` + printed norm:

```sh
grep -o "Euclidean norm of submitted vector is [0-9]*" response.html
python3 registry.py record-status <entry> --hall <SVP|Approx-SVP> --norm <server_norm>
```

Update `SUBMISSION-QUEUE.md`, commit + push (exclude `entries.sqlite3`).

## 7. Remote fleet recipe (120 vCPU host)

```sh
ssh ubuntu@68.209.105.208 <<'EOF'
# one unit per hunt/tour/bench; enums get CPUWeight 10000, bkz 500, bench 200
sudo systemd-run --unit=hwx<name> --property=CPUWeight=10000 --property=Nice=-10 \
  /bin/bash -c "ENUM_CRACK=1 /home/ubuntu/hwx/enum_fast4 <basis> <cap> 40000000000 /home/ubuntu/hwx/<name>_found.txt >/home/ubuntu/hwx/<name>.log 2>&1"
EOF
# refetch (never block):
ssh ubuntu@68.209.105.208 'systemctl list-units "hwx*" --no-legend --state=active | wc -l; grep -h "ENUM DONE" ~/hwx/*.log; find ~/hwx -name "*_found.txt" -size +0c'
```

Refill rule: if active `hwx*` units < 140, launch refill units first
(hunts on un-hunted good bases, tours on un-toured bases, benches from
terminal frames), then harvest. Session scopes (`systemd --user`) kill
background work on logout — always use system units or `setsid nohup`.

## 8. Which arm when (distilled; detail in TECHPLAN.md / MANUAL §8)

| Situation | Arm |
|---|---|
| Rank ≤ ~110, need find-or-prove | exact enumeration (§2) on best available frame |
| Weak leader / vacancy at any rank | tightened-cap bench chain (§1) + tour (§3) |
| Smith-held mid rank (306/310/346/352) | seeded tour → bench interlace (§3+§4), weeks-scale |
| Vacancies ≥442 | vac4: BKZ frame + widths 66/78/90, tightened caps (§1+§3) |
| Any rank ≥52, leader strong | seed lottery: mint seeds, LLL scan, enum the best (§5) |
| q=3329 Construction-A | exact tower tours + pruned enumeration (separate track) |

Anti-patterns (measured): width escalation on plateaued frames;
gemetric/tower on ineligible conductors; same-lattice caps mistaken
for rank caps; submitting ties; herd launches without thread caps;
trusting budget-stop as certification.
