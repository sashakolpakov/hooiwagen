# Rank 456, index 457, seed zero

An exact determinant bound guarantees an Approx-band word in the first 282
physical coordinates. The cold benchmark used 298 coordinates. The original
organizer HNF has SHA-256
`26e83046764d9f283b49afa8214a6d560f56cd509819506284073069058772df`.
[Verified ZIP member and source](../downloaded-30-manifest.json)

The narrow worker reached a coefficient overflow at 4,114 of 4,560 bits in
242.93 process CPU seconds on Ubuntu. It saved a checked 4,113-bit auxiliary
basis. The wider worker started from that checkpoint, passed the guarded
step, and completed the literal 298-row HNF basis. An independent check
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

This establishes successful basis preparation. The searches still need a
signed nonzero word through the applicable organizer cutoff.
