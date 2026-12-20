# Rank 456, index 457, seed zero

An exact determinant bound guarantees an Approx-band word in the first 282
physical coordinates. The cold benchmark used 298 coordinates. The original
organizer HNF has SHA-256
`26e83046764d9f283b49afa8214a6d560f56cd509819506284073069058772df`.
[Verified ZIP member and source](../downloaded-30-manifest.json)

The narrow worker reached a coefficient overflow at 4,114 of 4,560 bits in
242.93 process CPU seconds on Ubuntu. It saved a checked 4,113-bit auxiliary
basis. The wider worker started from that checkpoint, passed the guarded
step, and completed the literal 298-row HNF basis in a further 66.32 process
CPU seconds. An independent check
expanded all 298 rows and verified the exact determinant. The uncompressed
full-precision frame SHA-256 is
`767b6765b831a8465b6c474ae00254d1be77e275f7e82aa60c21c6f9641799e3`.
[Original guard receipt](../../../../evidence/699eb2d91982cff332ed0763392f4be49e948410cfdbaf072b43cfceb1b035fe.gz)

Run the continuation from the parent directory with the original organizer file.

```sh
mkdir -p /tmp/hooiwagen-456-parent
gzip -dc ../../../evidence/699eb2d91982cff332ed0763392f4be49e948410cfdbaf072b43cfceb1b035fe.gz \
  > /tmp/hooiwagen-456-parent/result.json
gzip -dc rank456-457-0-precision/precision-checkpoint.basis.gz \
  > /tmp/hooiwagen-456-parent/precision-checkpoint.basis
python3 benchmark.py /path/to/organizer-456-457-0.hnf.gz /tmp/hooiwagen-456-wide \
  --expect-sha256 26e83046764d9f283b49afa8214a6d560f56cd509819506284073069058772df \
  --resume-precision /tmp/hooiwagen-456-parent/result.json --wide-rows \
  --hall both --widths 42 54 66 78 --tours 2 --nodes 800000 --seconds 900 --progress
```

The two narrow search arms subsequently hit a coefficient overflow during
width-42 tours. Each had verified a best squared norm of 1,187,082,605,122,093
before the guard. [Full-precision preparation and search receipts](../../../../evidence/731c366a809c1162503a21672157ba7994f67ddbf89ea847ebd09897ee059519.gz)

The wider search from that checked intermediate frame finished width 54 and
then reached its wall limit during width 66. Its best verified squared norm
was 78,650,697,625,491, above the Approx-SVP cutoff of 218,031,828,501.
This continuation used 720.03 process CPU seconds, with all prerequisite
preparation reported separately. [Wider search receipt](../../../../evidence/495fe242432df85a596ecbc49767a78d0d0ae185cf2470ef8625098022df6e56.gz)

The cold continuation priced a 336-coordinate support at one thirty-second
of the Approx cutoff. Its wide preparation took 262.82 process CPU seconds
and reached full precision. Widths 54 and 66 finished. The width-78 stage
reached the wall limit with an overall best checked squared norm of
34,488,574,135,619. The full capped run used 1,499.14 process CPU seconds.
The supported frames and total search budgets differ between the two runs.
[Larger-support receipt](../../../../evidence/821976d9ffb0d7513a2e4f153356cd00939e22b45bd78fc5fab1fef4241d9648.gz)

The exact squared upper bounds on existence in the literal
298-, 336- and 456-coordinate lattices are 60,264,898,501,
6,137,011,211 and 58,261,661. The extra room between the full
frame's bound and the cutoff motivates a separate full-support
control with the same native stage schedule. Each preparation
and search has its own receipt.

## Matched ambient-centering check

On the already paid 336-coordinate frame, the physical and centered
metrics used the same width 54, two tours and per-window budget.
The conductor is 457. The centered projection uses 337 columns by
combining the 121 equal centered padding entries into the coordinate
`-11 sum(x)/457`. This gives the full cyclic centered Gram form while
the final word is checked in the original physical norm.

| Projection metric | Projected visits | Native CPU seconds | Best physical squared norm |
|---|---:|---:|---:|
| Physical | 452,925,426 | 533.98 | 919,274,528,597,621 |
| Ambient centered | 462,196,088 | 632.70 | 925,421,875,895,067 |

Both finite schedules finished on the same remote host. The physical
arm had the shorter word, with both grades above the Approx cutoff.
[Centered receipt](../../../../evidence/614959b586a2dd42310a97ccf540e83264b7b6102fc1cabdc690bfcdd3488abf.gz)

From the parent directory, unpack the [paid basis](paid-336.basis.gz)
and choose either metric for a separate output directory.

```sh
gzip -dc rank456-457-0-precision/paid-336.basis.gz > /tmp/hooiwagen-456-paid.basis
python3 benchmark.py /path/to/organizer-456-457-0.hnf.gz /tmp/hooiwagen-456-centered \
  --expect-sha256 26e83046764d9f283b49afa8214a6d560f56cd509819506284073069058772df \
  --basis /tmp/hooiwagen-456-paid.basis --support 336 --wide-search --metric centered \
  --hall approx --widths 54 --tours 2 --nodes 800000 --seconds 900
```
