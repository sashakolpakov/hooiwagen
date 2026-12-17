# Time to a fixed squared length on the two rank-256 conductor-512 inputs

A search starting from the organizer HNF returned squared norms at most 601,161,490 on both inputs. This is Gauraha’s published squared length on seed zero. The held-out seed used the same numerical target. Every reported word has 256 original integer coordinates.

| Seed | First qualifying squared length | CPU s to first | Wall s to verification, upper bound | Best on exit | Complete CPU s | Complete wall s |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 573,723,371 | 160.01 | 586.86 | 573,723,371 | 160.43 | 588.26 |
| 1 | 568,974,923 | 147.92 | 497.42 | 518,793,451 | 159.92 | 541.58 |

Both clean commands ran on a shared Apple M5. The CPU clock includes HNF acquisition, basis preparation, reduction, the sieve up to emission, and the parent’s integer verification. The complete command also priced the final 56,633 database entries. Instrumenting and compiling the shared upstream G6K kernel cost 11.65 CPU seconds once. [Timing and build records](timings.json)

Formation used a degree-16 coefficient field. At each descent to half the degree, splitting even and odd powers gives two generators over the smaller ring for every old generator. This preserves the integral span and lets the reducer work at degrees 8, 4 and 2. Exact original evaluation and a full determinant of absolute value P verified each accepted basis. The ordinary comparison formed a nested rank-256 basis directly. Initialization cost 24.29 and 25.80 CPU seconds for the field bases and 89.69 and 88.86 for ordinary nesting.

The matched arms used the same 16 overlapping width-128 panel updates, block sizes 48, 54, 56 and 58, one width-160 update at block size 58, and identical stock BGJ1 settings on 112 rows through active dimension 68. With five intermediate diagnostic sieve calls included, the field arms took 171.53 and 175.04 CPU seconds and reached the best grades in the table. The ordinary arms took 243.62 and 236.64 CPU seconds and reached 637,161,264 and 628,290,230. The single-command clocks above omit the intermediate diagnostics. Separate deeper runs in the companion benchmark attained shorter words.

Run `python3 verify.py --rank256-cold /path/to/rank256-cold` with the companion organizer fixture. Python’s standard library is sufficient. The verifier regenerates each complete organizer HNF and checks the original file digest, both physical prefixes per input, every native emission, the retained signed records, and their first qualifying and best grades. The original producer counted final database rows and checked full-basis determinants. This compact replay checks the retained physical output. [Independent replay](replay.json)
