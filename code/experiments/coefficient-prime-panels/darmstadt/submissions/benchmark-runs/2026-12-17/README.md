# Stock solver timings, 17 December 2026

The listed-input benchmark ran upstream flatter once on each of the 164 distinct fixtures in the frozen 374-posting snapshot. It returned 25 complete bases with 1,716 literal rows. The other 139 processes reached the two-second CPU guard and produced no complete basis. All 1,716 returned rows fell in the Approx band. Two results would fill then-vacant dimension slots. Each of those inputs already had a shorter published SVP-band vector. [Listed fixture measurements](listed-164.csv)

| Input group | Fixtures | Literal rows scored | CPU seconds | Wall seconds |
|---|---:|---:|---:|---:|
| Listed fixtures, stock flatter | 164 | 1,716 | 304.017 | 250.810 elapsed with two workers |
| Fresh 56 / 60, flatter and BKZ36 | 24 | 2,784 | 21.198 | 28.524 summed case time |
| Fresh 64 / 66, flatter and BKZ36 | 24 | 3,120 | 25.949 | 38.408 summed case time |
| Fresh 60 / 64 / 66, stock G6K | 12 | 369,000 | 58.479 | 83.066 summed case time |

For the listed fixtures, the CPU column counts native child user and system time, including 279.137 seconds on guarded cases. The soft CPU limit was two seconds, the hard backstop three seconds, and the wall timeout 30 seconds. Across the two workers, child wall times summed to 498.606 seconds. The per-fixture file records the status and exit code for every attempt. A blank score means the process returned no scored row in that band. [Source parameters and checksums](summary.json)

For the 48 fresh two-stage fixtures, rows from each complete flatter and BKZ36 basis entered the comparison. Every BKZ36 process returned a complete verified basis at its two-tour limit (exit 8). The remaining 12 fixtures used the same ordinary preparation followed by the single-threaded stock G6K schedule. The 369,000 counted rows are the literal terminal outputs. The two hall columns give the shortest scored row in each exclusive band for that input. A reported Approx row can therefore be longer than an SVP-band row from the same run. [Fresh fixture measurements](fresh-60.csv)

Each fresh case clock starts immediately before generating the organizer HNF and includes the measured process and child CPU through the recorded checks and output archival. For the 48 two-stage cases, the generator column times the generator command. For the 12 G6K cases it also includes input authentication. Individual stage clocks leave some validation and file-handling overhead in the case totals. The 12 terminal-bank replays took a further 1.727 CPU seconds. The fresh case totals exclude interpreter startup, offline review and registry intake.

The compressed archive preserves the original per-case timing JSON bytes for all 224 attempts and the 12 terminal-bank audit receipts. Match the member named in either CSV to its SHA-256 column. The original inputs, signed entries and supporting observations are indexed in the registry. [Timing receipts](timing-receipts.tar.gz) · [Entry index](../../INDEX.md)
