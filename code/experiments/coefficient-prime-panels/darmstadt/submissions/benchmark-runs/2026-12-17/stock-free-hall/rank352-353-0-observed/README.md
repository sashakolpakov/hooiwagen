# Rank 352, prime conductor 353, organizer seed 0

The complete width-60 Hooiwagen run returned a retained physical witness
of squared length **91,162,723,313**, below the organizer Approx-SVP
cutoff of **129,796,705,046** and above its SVP cutoff of **24,281,374**.
The signed word is row 233 of an exact 274-row retained frame with
trailing zero padding through dimension 352. Its first HNF coefficient
is −106,286.

| Recorded stage | CPU seconds | Elapsed seconds |
|---|---:|---:|
| First qualifying observation, squared length 126,804,742,901 | 1.30874 | 2.61438 |
| Selected observation, tour 3/window 184 | 51.221 | 93.6057 |
| Complete observed width-60 worker | 54.204096 | 98.625341 |
| Final width-60 stage including verification | 54.501814 | 98.958124 |
| Selected acquisition chain including preparation | 254.022295 | 510.215393 |

The observer elapsed clock starts after loading the input frame. The
acquisition chain sums the separately recorded stage clocks. The
standalone verifier checks the original HNF, determinant and membership
of every retained basis row, and the exact grade and membership of each
signed improvement logged by the three completed tours.

Run using Python and python-flint.

```sh
python3 ../replay_observed.py .
```

The included provenance identifies the original organizer archive
member and the exact preparations. The separate acquisition-side replay
also verified determinants and physical memberships of the ancestral
frames and reproduced the native input digest. This packet contains the
completed signed return. An independently verified earlier in-flight
checkpoint is preserved in a separate directory.
