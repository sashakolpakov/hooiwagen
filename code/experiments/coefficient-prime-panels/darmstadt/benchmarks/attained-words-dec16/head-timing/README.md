# Reordering the exact 48-dimensional head search

The two official Darmstadt inputs have rank 512, conductor 1024 and seeds zero and one. On each, take the first 160 rows of the published 960-CPU-second basis and let H be its first 48 rows. A label v gives 112 integers on the other rows. The task is to enumerate every word in v+H through an inclusive squared radius. A label is guarded when its 2-million-node limit or the shared 80-million-node limit prevents completion.

| Seed and set of 64 labels | Ordering | Complete | Hits | Nodes | Tree CPU s | Total CPU s | Total wall s |
|---|---|---:|---:|---:|---:|---:|---:|
| 0, first 64 | Original | 64 | 0 | 5,968,688 | 0.299 | 1.543 | 1.605 |
| 0, first 64 | Reversed dual | 64 | 0 | 138,875 | 0.019 | 1.469 | 1.513 |
| 1, first 64 | Original | 64 | 0 | 26,401,890 | 1.132 | 2.260 | 2.274 |
| 1, first 64 | Reversed dual | 64 | 0 | 179,163 | 0.023 | 1.419 | 1.427 |
| 0, pooled | Original | 0 | 0 observed | 80,000,000 | 3.848 | 5.061 | 5.149 |
| 0, pooled | Reversed dual | 64 | 1 | 18,605,374 | 0.845 | 2.250 | 2.284 |
| 1, pooled | Original | 0 | 0 observed | 80,000,000 | 3.735 | 4.839 | 4.865 |
| 1, pooled | Reversed dual | 64 | 1 | 11,574,234 | 0.580 | 1.934 | 1.984 |

The first set takes the first 64 entries in file order from the selected full-penalty stock shortlist. The radii are the incumbent squared lengths 489,983,142,723 and 575,923,014,045. The second set pools addresses from three precomputed projected stock shortlists, ordered by attained head-corrected grade. It uses radii 758,890,263,187 and 823,576,412,369. The single word at each of those radii was also supplied as a positive validation control before the timed traversals. Every table entry uses the same signed labels, radius, search kernel and work limits as the corresponding other order.

The original chart uses dual LLL followed by the inverse transpose on the head basis. The alternative takes two stock BKZ-24 tours of an integer approximation to that dual Gram, reverses the corresponding primal slots, and size-reduces while preserving their order. A short last reciprocal vector gives a large last primal Gram–Schmidt spacing. Both transforms are checked unimodular. The proposal arithmetic does not enter the proof. The original warm-filesystem timing includes reading and verifying the source, reacquiring the transform, preparing the search packet, and checking the physical output. Upstream frame acquisition and projected stock bank generation are separate. The former took 960.60 / 959.79 solver CPU seconds. Each of the three stock schedules used 45 solver CPU seconds per input. Per-stage historical CPU and wall clocks are in [timed.json](timed.json).

## Independent offline replay

Install Python with python-flint and a C++17 compiler supporting 128-bit integers. Place this directory beside the published `prefix-codes` fixtures. Run `python3 verify.py`, or supply the directory with `--prefix-codes PATH`. The only external files read are its `fixtures.json`, `frame-0.gz` and `frame-1.gz`. An eight-arm replay includes the two guarded controls. The inputs are the acquired signed frames and frozen labels. This verifier reproduces the geometry, visits and physical outputs. The archived times are measurements from the original alternating-order trial.

For each tail t and transformed head with Gram G, form the exact head coordinates u and the rational squared distance p from the real head span. The physical squared norm at integer z equals p+(z+u)G(z+u)ᵀ. Write u=m+f with integral m and centered f. For the archived lower triangular T the replay proves 128²G−TTᵀ positive definite by exact elimination. After changing the integer variable by m, round each coordinate of fT. For an integer reading a, max(0,|a|−1)² is a lower bound for the corresponding exact squared reading. The tree enumerates the inclusive outward search with these lower prices. The replay checks the rational budgets, per-label statuses and every accepted original signed word. The guarded runs certify their reported work counts only. [Verifier](verify.py) · [Search kernel](tree.cpp)
