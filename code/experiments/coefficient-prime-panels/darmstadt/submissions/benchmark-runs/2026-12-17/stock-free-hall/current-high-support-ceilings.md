# Exact volume thresholds for six high-rank organizer inputs

A prefix containing coefficient zero defines the kernel of an
evaluation map onto the field of size \(P\). Its determinant in
the supported Euclidean space is \(P\). For even support \(d=2h\)
and the rational lower bound \(a/b<\pi\), the integer test
\[
(a q)^h > 2^d P h! b^h
\]
certifies a nonzero member at squared norm at most \(q\).
The reported support is the first even support to pass this
sufficient test at the organizer Approx cutoff. These values
bound existence from above. They leave occupancy of smaller
supports open.

If \(L\) is the SVP maximum and the strict Approx target is
\(U\ge4L\), an acquired word of squared norm \(q\le L\) also
supplies a vector in the Approx band by the integer multiplier
\(k=\lfloor\sqrt{L/q}\rfloor+1\). Its squared norm is strictly
greater than \(L\) and is at most
\((\sqrt L+\sqrt q)^2\le4L\). In particular, the volume
certificate at \(U\) implies a vector in that numerical band
on these large vacant inputs. This inference is about existence
and exact routing, with any multiplier explicit in the derivation.

| Rank / index / seed | First even support certified at Approx cutoff | Approx cutoff |
|---|---:|---:|
| 378 / 379 / 0 | 242 | 149,510,185,068 |
| 384 / 485 / 0 | 246 | 154,172,951,052 |
| 396 / 397 / 0 | 254 | 163,991,127,822 |
| 418 / 419 / 0 | 268 | 182,949,107,659 |
| 448 / 449 / 0 | 286 | 210,287,901,037 |
| 508 / 509 / 0 | 322 | 270,319,266,314 |

[Exact grades and HNF hashes](current-high-support-ceilings.json)
