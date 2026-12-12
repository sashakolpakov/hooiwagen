# Where the five pilot runs reached a shortest-vector coset

Alexander Kolpakov

The raw targets occupied a **nonzero** shortest-vector class at 28 of 40 anchors. Babai returned a shortest vector at 19 of those 28. Eleven anchors had no shortest-vector class represented at all, one had only the zero class, and nine had a represented nonzero winning class but returned no shortest vector. Across the five inputs, 921 of 40,960 anchor–target incidences landed in nonzero winning classes and 147 produced a shortest vector. These counts include repeated targets of the same quotient class. On every input at least one anchor succeeded. [Frozen protocol](PROTOCOL.md) · [All per-anchor counts, exact common-class residues and work](../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/results.json)

| Input | Raw / corrected minimum | Anchors with a nonzero winning class / Babai hit | Targets in nonzero winning classes / yielding a minimum | Distinct signed minima covered in nonzero classes / returned by Babai, out of 64 |
|---|---:|---:|---:|---:|
| fresh-nonfree-2 | 109 / 100 | 3 / 2 | 167 / 5 | 59 / 3 |
| hermitian-nonfree-12 | 126 / 122 | 7 / 6 | 225 / 36 | 62 / 17 |
| hermitian-nonfree-13 | 128 / 114 | 5 / 4 | 113 / 30 | 56 / 20 |
| hermitian-nonfree-14 | 94 / 94 | 7 / 6 | 302 / 72 | 48 / 27 |
| hermitian-nonfree-15 | 109 / 105 | 6 / 1 | 114 / 4 | 51 / 3 |

The union in the last column counts each signed vector once per input, before closing under rotations. For example, column 27 on fresh-nonfree-2 supplied 98 targets in 48 different minimum-containing classes and Babai missed all of them. Five other anchors on that input provided no such class. At fixed targets and anchors these two misses require different remedies. Exact ordinary CVP on any represented nonzero winning class would recover a minimum. It need not return every tied vector in that class.

The only zero-class exception was column 21 on seed 14. Its orbit lattice contains all 64 certified minima. Three raw targets were in its zero class and nearest plane returned zero for each. Including this class would inflate the apparent count of exploitable targets from 921 to 924. Raw Gram-LLL already returned one literal shortest vector on this input. On the four other inputs it returned none from the 1,024 raw columns and pairs.

All five workers completed under 60 seconds each, totaling 25.23 measured case-seconds. The diagnostic repeated five ambient and 40 orbit-basis Gram reductions. It processed 40,960 anchor–target classes and 2,560 anchor–minimum classes and compared the original energies and cosets of all 40,960 Babai outputs. The 320 signed reference vectors were checked for integrality, energy and rotation closure. Shell completeness comes from the earlier independent references. The historical selector was already complete before this diagnostic froze. [Freeze manifest](../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/freeze.json) · [Diagnostic code](../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/diagnose.py) · [Historical selector](../affine-orbit-pilot/RESULTS.md)

The diagnostic manifest SHA-256 is `3101aadc7a51229171cd304e1a0d48f2d11d03d85a178ff7600ea4cc79ac76a9`. The result SHA-256 is `077981309cb4c6617a939970d4a23a0e9f00721c166655ec66914c3ae4fa08a8`.

The [separate diagnostic of the later holdout miss](holdout-misses/RESULTS.md) found that the raw menu reached all 64 shortest words in nonzero classes on fresh-nonfree-6, although every Babai output missed.

The [degree-64 product check](degree64/RESULTS.md) gives the complementary outcome. All eight anchors missed every shortest-vector class, including the zero class.
