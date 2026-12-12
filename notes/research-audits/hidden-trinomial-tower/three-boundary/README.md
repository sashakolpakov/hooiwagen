# Frozen checks at the dominance threshold three

The four coefficient-recognition cases were frozen before their outcomes. Two
use the boundary coefficient ratio three, including negative B; two use a
128-bit B and A=3B+1. The recognizer changes only the original dominance gate
from four to three. Its height bound and rational reconstruction are unchanged.

All four cases recovered the exact planted field element. Across 48 winding
trials, eight reached a bounded rational lift and four passed the final checks.
The archived output retains every rejection count and the elapsed times.

The degree-16 boundary test is an independent replication of an already
specified example, not a fresh discovery. Its complete signed shell has minimum
6 and 256 vectors: 112 pure even, 112 pure odd, and 32 mixed. Of 112 even child
roots, 16 have two mixed partners and 96 have none. Direct physical enumeration
and PARI agree on the entire signed set.

These checks test coefficient recognition and a finite shell. They do not
execute the general prescribed-generator step or establish the arbitrary
nonprincipal-base theorem by experiment. See the [working proof](../../../UNKNOWN_HEIGHT_TRINOMIAL_TOWER.md)
and the [independent extension audit](independent-proof.md).

## Preserved files

- [Protocol](../../../../code/research-audits/hidden-trinomial-tower/three-boundary/frozen/protocol.json), [original replay](../../../../code/research-audits/hidden-trinomial-tower/three-boundary/frozen/replay.py), and
  [results](../../../../code/research-audits/hidden-trinomial-tower/three-boundary/frozen/results.json) are byte-identical copies of
  `/private/tmp/hooiwagen-trinomial-three-v1/`.
- [Native GP definitions](../../../../code/research-audits/hidden-trinomial-tower/three-boundary/frozen/native.gp) preserve the exact source hash
  checked by that protocol, independently of later repository changes.
- [Manifest](../../../../code/research-audits/hidden-trinomial-tower/three-boundary/ARCHIVE.json) records all hashes and original paths. The separate
  proof supplement was written after the replays and is identified as such.

## Reproduction

With Python 3 and PARI/GP (`gp`) available, run from any directory:

```sh
python3 -B /path/to/morerumor/research-audits/hidden-trinomial-tower/three-boundary/run_frozen.py
```

The launcher verifies the frozen bytes and relocates only the old script's
filesystem bindings. It prints new results to standard output and leaves the
archived results unchanged. Recognition calls retain their original 30-second
limit. The frozen script's direct entry point assumes its original absolute
workspace path; use the launcher for a relocated checkout.
