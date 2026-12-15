# Darmstadt ideal challenge comparisons

The official inputs use the coefficient norm. A signed count includes each vector and its negative. Trials ran serially with fplll 5.5.0 on an Apple M5 shared with other programs. Small wall-time differences are sensitive to system load.

Read the signed coefficient vectors with `gzip -dc shortest-vectors.json.gz`. The download contains 624 signed words across eight small official instances, the official rank-64 instance and D8. For a fresh complete-ball run, `count_panel.py --vectors FILE` saves the sorted vectors through the requested radius. [Download the verified shortest-vector coordinates](shortest-vectors.json.gz)

## Complete counts at the same radius

Each cell gives median wall seconds and the number of explicit shortest vectors returned out of the independently checked total. The official rank-16 and rank-32 rows start from the original seed-zero HNF. All three methods pay for basis reduction and original-coordinate verification. Both counters receive the same inclusive squared cap. The fplll command `-a svp -m proved` receives the basis alone. [Per-trial results, exact counts and digests](full-shell-results.json)

| Input | Squared cap | fplll proved SVP | fplll complete count | Hooiwagen complete count |
|---|---:|---:|---:|---:|
| Official rank 16 | 1,711,513 | 0.323 s, 1/32 | 0.337 s, 32/32 | 0.276 s, 32/32 |
| Official rank 32 | 2,854,632 | 0.399 s, 1/64 | 0.428 s, 64/64 | 0.330 s, 64/64 |
| D8 tie control | 2 | 0.320 s, 1/112 | 0.310 s, 112/112 | 0.245 s, 112/112 |

A separate cold replay from official HNFs gave neither method a cap. Median wall time for fplll’s one proved word and Hooiwagen’s full shell was 0.355 s and 0.296 s at rank 16, and 0.398 s and 0.360 s at rank 32. The shell method acquired its radius from the best reduced row.

In the shared-cap table each of the three methods runs first once. The two complete-ball kernels return counts by squared norm, antipodal pairs and a digest of the sorted original vectors. The C++ fplll adapter uses unpruned enumeration, a checked radius allowance for floating-point error and exact integer evaluation. [Comparison driver](count_panel.py) · [fplll adapter](fplll_ball.cpp) · [Integer search](closed_ball.cpp)

D8 consists of integer vectors with even coordinate sum. The complete counters both use a common factor of eight in their search coordinates and check the unscaled outputs. Squared norm 2 gives four sign choices on each pair of coordinates, hence 112 words, or 56 antipodal pairs. Negacyclic rotation of any one returned vector gives 16 signed words in one of the seven orbits. At squared norm 4 there are 16 signed coordinate doubles and 1,120 signed four-coordinate words. Both counters returned the resulting nonzero ball counts of 0, 112 and 1,248 at caps 1, 2 and 4.

### Rank 64

Both rank-64 methods start with the same verified reduced basis and public candidate. Times exclude that initial shared reduction. At the first squared norm 4,906,283 the project certified **128/128 signed shortest vectors in 179.16 s wall** (123.38 s CPU), including fitting its width-40 search form and checking the original words. The completed search visited 3,247,613,667 nodes and 96 leaves. They form a single signed rotation orbit of the public candidate. Either method can generate that orbit immediately. The measured shell search certifies that it is exhaustive.

The direct fplll count used 2.310 s on a basis search. BKZ-40 won by the predeclared score below. It certified the nonzero ball at squared cap 2,800,000 was empty in a further 16.008 s (518,620,314 nodes). At cap 4,906,283 the separate 600-second trial timed out at 600.006 s. That trial had no progress stream. A separate instrumented trial on the same basis timed out at 60.007 s. It emitted three distinct sign pairs at 0.875, 7.643 and 40.521 s from adapter startup. All six observed signed vectors passed the original HNF check. The archival one-vector fplll command ran to a separate 240-second limit. [Complete-count trials](full-shell-results.json) · [One-vector trial](public-svp-results.json)

The hybrid run also gave fplll the project's orbit inequality. It fit and verified a width-40 profile, selected the 1:2 mixture out of six ellipsoids, and gave fplll the lifted BKZ-40 basis. Its native traversal sought representatives for expansion under signed rotations. The 300.016 s timeout included 3.047 s of setup. No projected-word callback occurred before the stop. The public candidate was available throughout.

In a separate published one-vector experiment, Narisada et al. report 17 s for their rotation-based Gauss sieve at rank 64 and conductor 128 on a 3 GHz Intel Core i5, using their own experimental inputs. [Narisada et al., §5 and Table 1](https://globals.ieice.org/en_transactions/fundamentals/10.1587/transfun.2020CIP0014/_pdf#page=9)

## Rank-256 cofactor lower bound

On the official seed-zero rank-256 HNF, the certified squared minimum lies between **1,197,304 and 33,499,932**. The upper endpoint follows from Blichfeldt's bound. For the lower endpoint, let \(I\) be the challenge ideal of prime index \(P\). Every nonzero word \(x\in I\) gives an integral cofactor ideal \(A=(x)/I\) with \(q(x)^{128}\ge P N(A)\). The dyadic prime is principal, and the smallest odd prime-ideal norm is 7,681. Below \(7{,}681^2\), the odd part of any cofactor has at most one prime factor counted with multiplicity. Norming the principal product \(IA\) to the degree-32 and degree-16 subfields gives two necessary class equations. The first 4,294 norms leave four root exponents over \(p=17{,}049{,}089\), namely 99, 227, 355 and 483. The replay obtains the exponents and primitive root from the class computation. [Class equations and order certificates](verify.gp) · [Original 285.24 s screen](rank256.json)

Put \(z=\zeta_{512}^2\) and work in the degree-64 subfield of \(\mathbb Q(z)\) fixed by \(z\mapsto-z^{-1}\). Exponents differing by 256 induce the same place there. Let \(J\) be the product of the challenge and candidate places in this field. If \(J=(g)\), the fractional ideal \(U=J/\overline J\) contains \(g/\overline g\) of normalized trace squared length one. For the two distinct contractions the verifier checks the full basis of \(U\) and enumerates its closed unit ball by rational LDL decomposition. The two trees visited 20,021 and 26,323 prefixes and returned only zero. All four orientations are therefore excluded, including after multiplication by a power of the dyadic prime. A further class scan rejects all 691 candidate norms in \((17{,}049{,}089,20{,}000{,}000]\). An independent sieve checks the candidate inventory of each scan. [Full replay and counts](rank256-extension.json) · [Exact ball verifier](cofactor_unit_ball.py)

For the basis check, clear denominators by \(D=Pp\). In the integral basis \(1,z^j+(-1)^jz^{-j}\) for \(1\le j\le63\), the ambient Gram is \(\operatorname{diag}(1,2,\ldots,2)\). At each prime dividing \(D\), membership in \(DU\) requires support only at the conjugate place modulo the prime and vanishing modulo its square at the selected place. The verifier checks both conditions by evaluation, using Hensel lifting for the second. It divides the resulting Gram by \(D^2\) exactly and checks determinant \(2^{63}\). Since \(U\) has ideal norm one, that determinant proves the proposed rows span the whole fractional ideal. [Basis for 99 and 355](basis-99.json.gz) · [Basis for 227 and 483](basis-227.json.gz)

The original flatter basis proposals took 13.33 and 14.49 s, respectively. The original continuation alone took 74.61 s. To replay with the recorded bases, install PARI/GP and python-flint and run the command below on the extracted official file. It reruns both class scans, verifies the bases, and enumerates both balls. The fresh public replay took 432.613 s for the initial screen, 12.031 s for the two stored bases and their unit balls, and 98.116 s for the continuation, or 542.759 s in total on the shared arm64 host (PARI/GP 2.17.4, Python 3.14.6, python-flint 0.9.0). The search for a shortest rank-256 word remains open. [Official rank-256 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim256.zip) · [Replay driver](cofactor_extension.py)

```sh
python3 cofactor_extension.py /path/to/ideallatticedim256index512seed0.txt --rows /tmp/rank256-class-rows.txt
```

The default command above reproduces the certificate through cofactor norm 20,000,000. Starting from that certificate, the adjacent interval \((20{,}000{,}000,25{,}000{,}000]\) contains 1,147 possible odd prime-ideal norms, all split primes. The degree-32 class test excluded 1,144. For each of the remaining primes (20,144,129, 21,225,473 and 22,547,969), eight top orientations passed in degree 32 and sixteen passed in degree 16. The two sets were disjoint at each prime. No degree-64 search was needed. Since \(25{,}000{,}000<7{,}681^2\), the earlier exclusion of purely dyadic cofactors and the complete odd-prime inventory give \(N(A)\ge25{,}000{,}001\). The resulting squared minimum bound is \(\lceil(25{,}000{,}001P)^{1/128}\rceil=1{,}197{,}304\). The next viable cofactor above the cutoff remains unknown. [Incremental result and orientation counts](rank256-window-25m.json)

To verify just this additional interval, use the official file, Python 3 and PARI/GP. The original incremental run took 198.65 s for the class scan and 199.08 s through verification on the shared arm64 host. The public replay took 270.73 s for the class scan and 271.39 s through verification, and matched the original transcript byte for byte. Both timings exclude the earlier certificate. The command checks the prime-power inventory by sieving and recomputes the orientation intersections from the certified class labels.

```sh
python3 cofactor_extension.py /path/to/ideallatticedim256index512seed0.txt --from-20m --rows /tmp/rank256-class-20m-25m.txt
```

## Reproduce the comparisons

Compile both kernels from this directory with the fplll 5.5.0, MPFR and GMP development libraries. Python requires python-flint, NumPy and SciPy for the full panel. Fetching the inputs checks the official file digests before saving them.

```sh
c++ -O3 -std=c++17 fplll_ball.cpp $(pkg-config --cflags --libs fplll mpfr gmpxx) -o /tmp/fplll-ball
c++ -O3 -std=c++17 closed_ball.cpp -o /tmp/closed-ball
D=/tmp/darmstadt-inputs
python3 public_compare.py --fetch-only "$D"
panel() { python3 count_panel.py --fplll-ball /tmp/fplll-ball --project-ball /tmp/closed-ball "$@"; }
panel --d8 --cap 2 --repeat 3 --one-vector --output /tmp/d8-count.json
for cap in 1 4; do
    panel --d8 --cap "$cap" --repeat 3 --output "/tmp/d8-$cap-count.json"
done
panel --instance "$D/ideallatticedim16index32seed0.txt" --cap 1711513 --repeat 3 --one-vector --output /tmp/darmstadt-16-count.json
panel --instance "$D/ideallatticedim32index64seed0.txt" --cap 2854632 --repeat 3 --one-vector --output /tmp/darmstadt-32-count.json
```

The additional rank-16 and rank-32 checks use seeds 1, 2 and 3, with one run per kernel per input. Both methods finished on all six and their sorted coordinate digests agreed with the earlier independent records, giving eight checked small official instances including seed zero. In seed order, rank 16 returned 32 words at each of the caps 1,810,804, 1,676,248 and 1,732,211. Rank 32 returned 64 words at each of 2,799,709, 2,862,166 and 2,690,107. To replay one, download its official HNF and check the input and vector digests. [Official generator](https://www.latticechallenge.org/ideallattice-challenge/generator.php)

```sh
rank=32
seed=1
file="$D/ideallatticedim${rank}index$((2*rank))seed${seed}.txt"
curl -fsS -d "dimension=$((2*rank))&seed=$seed&sent=true" https://www.latticechallenge.org/ideallattice-challenge/generator.php -o "$file"
panel --instance "$file" --cap 2799709 --output /tmp/darmstadt-32-seed1-count.json
```

### Rank-64 commands

For the raw fplll count, the basis selector tries unimodular insertions from the candidate's rotation orbit and BKZ block sizes 32, 40, 45 and 50. It checks the determinant and original memberships for every candidate basis, then selects the smallest sum of estimated suffix-ball volumes. The receipt records the costs of all trials. Use a new or empty output directory. Set `FPLLL_STRATEGY` if fplll's installed BKZ strategy file is in a nonstandard location. The separate range check bounds the signed integers used by fplll 5.5.0 on the recorded rank-64 basis. [Basis selection](prepare_basis.py) · [Integer range check](verify_enumlib_range.py)

```sh
I="$D/ideallatticedim64index128seed0.txt"
python3 prepare_basis.py "$I" /tmp/darmstadt-bases
python3 verify_enumlib_range.py /tmp/darmstadt-bases/selected.basis
python3 public_compare.py --ranks 64 --method shell --seconds 600 --input-dir "$D" --output /tmp/darmstadt-64-project.json
raw64() { python3 count_panel.py --instance "$I" --basis /tmp/darmstadt-bases/selected.basis --fplll-ball /tmp/fplll-ball "$@"; }
raw64 --cap 2800000 --seconds 120 --output /tmp/darmstadt-64-empty.json
raw64 --cap 4906283 --seconds 600 --output /tmp/darmstadt-64-shell.json
raw64 --cap 4906283 --seconds 60 --backend default --progress --output /tmp/darmstadt-64-progress.json
```

The hybrid command below records completed stages as JSON lines and progress on standard error. It uses GNU `timeout` (often installed as `gtimeout` on macOS). GNU timeout uses exit status 124 when the limit is reached. Pass `--saved-weights` to replay the exact stored weights on another numerical stack. That mode excludes fitting from the measured work. [Hybrid driver](orbit_fplll_ball.py) · [Rank-64 basis and public word](rank64.json)

```sh
timer=$(command -v timeout || command -v gtimeout)
"$timer" --kill-after=5s 300s env FPLLL_BACKEND=native FPLLL_PROGRESS=1 \
    python3 orbit_fplll_ball.py 4906283 --instance "$I" --certificate rank64.json --ball /tmp/fplll-ball \
    > /tmp/darmstadt-64-hybrid.jsonl 2> /tmp/darmstadt-64-hybrid-progress.jsonl
```

## Archived one-vector comparison

The earlier 14 trials used a separate driver. The receipt preserves the three fresh-process times per method on each small input, the two single rank-64 trials, compiler and source hashes. At rank 64 fplll inserted the public candidate by a unimodular change of basis, spent 0.471 s on BKZ-32, then entered proved SVP. The earlier project run took 187.29 s for all 128 vectors. The initial shared reduction, network transfer and compilation are excluded. [Archived measurements](public-svp-results.json) · [Published rank-64 candidate](https://www.latticechallenge.org/ideallattice-challenge/solution.php?id=249&filename=alphasvphalloffame.txt)

Run both historical arms on macOS or Linux using the dependencies above and the fplll executable on PATH.

```sh
python3 public_compare.py --output /tmp/darmstadt-one-svp.json
```

Omit `--input-dir` to download to a temporary directory. Pass `--input-dir /tmp/darmstadt-inputs` for offline use and `--ranks` for a subset. The official generator uses the cyclotomic conductor in its dimension field. Rank 64 comes from the downloadable archive. [Seed generator](https://www.latticechallenge.org/ideallattice-challenge/generator.php) · [Rank-64 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim64.zip)
