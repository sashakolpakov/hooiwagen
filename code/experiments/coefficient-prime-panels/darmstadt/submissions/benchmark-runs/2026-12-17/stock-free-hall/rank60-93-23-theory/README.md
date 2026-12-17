# Rank 60, index 93, seed 23

The original-HNF Hooiwagen acquisition returned squared length
**4,418,579** in the Approx band **[4,401,492, 4,434,613]**.
Its signed HNF coefficient is −303. The frozen listed score was
4,434,614 squared. The selected path cost 3.077309 CPU seconds
and 5.513775 summed stage seconds. These clocks include the
actual signed-pair scan after preparation. [Signed registry receipt](../93-23-band-native-eta75-b45-b55-phase.json) ·
[Independent original-HNF check](verified.json)

The winning word is rotation 15 of row 3 of the width-55 basis.
The usual minimum-per-row phase scan returns rotation 10 of the
same row, whose squared length 4,354,907 routes to SVP. The
full ordinary scan returned zero candidates in the requested
Approx band. Applying the band during the scan retained rotation
15. The separate exact fiber search reached its 80-million-node
guard on fibers zero through three, and exhausted fiber four.
Its signed return was in the shorter band. [Same-frame comparison](readout-control.json) ·
[Separate fiber diagnostics](tour55-exact-band.json.gz)

The portable direct replay reads all 5,580 single coefficient
rotations from the exact saved frame.

```sh
python3 band_phases.py /path/to/organizer.hnf.gz \
  93-23-band-native-eta75-b45-b55.basis.gz 4401492 4434613 \
  --output /tmp/hooiwagen-rank60-band.json
```

Run this command from the parent directory. It verifies the
determinant, original integer membership, signed grade and band.
The recorded replay also checks that the donor and phase agree
with the independent acquisition. [Single-phase replay](singles-replay.json)
