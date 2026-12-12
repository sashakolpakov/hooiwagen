# Independent replay of the dyadic path and residue-lift checks

All three existing local fixture scripts reproduced their reported counts. Each ran once, with 60 seconds and 64 KiB per output stream. The source file hashes before and after each invocation agreed. No invocation timed out, produced stderr, or exceeded its output limit. These are replays of selected existing fixtures. The local timings are from concurrent processes under Python 3.14.6 and PARI/GP 2.17.4. [Commands and limits](../../../../code/research-audits/cm-packet-audit/peer-replays/replay_once.py) · [Brandt run](../../../../code/research-audits/cm-packet-audit/peer-replays/brandt.json) · [Unary run](../../../../code/research-audits/cm-packet-audit/peer-replays/unary.json) · [Quaternionic run](../../../../code/research-audits/cm-packet-audit/peer-replays/quaternion.json)

## Dyadic diagonal returns

| Field degree | Norm-four numerators | Stabilizer | First return beyond adjacency | Count there | Count at radius n−2 |
|---:|---:|---:|---:|---:|---:|
| 8 | 2,848 | 32 | 2 | 4 | 56 |
| 16 | 19,520 | 64 | 6 | 8 | 192 |
| 32 | 143,488 | 128 | 14 | 16 | 704 |

The 1.70-second run generated every two-lane norm-four numerator from the signed monomials and the matched negacyclic correlations of the two nonempty lanes. It checked both parities and divided by the measured stabilizer. At degree eight an independent loop enumerated all 29,152 ambient squared-length-four vectors and explicitly computed convolution and repeated dyadic division. Degrees 16 and 32 used the correlation method. The computation measures returns to the written standard maximal order. It does not reconstruct a hidden placement or run the quantum reflective-neighbor algorithm. [Full diagonal output](../../../../code/research-audits/cm-packet-audit/peer-replays/brandt.stdout.txt) · [Source](../../../../code/experiments/dyadic_brandt_paths.py) · [Theorem and finite check](../../../DYADIC_BRANDT_PATHS.md)

## Prescribed norm-three residues

| Model | Degree and residue | Norm-four graph words | Pair trials or glue matches | Marked automorphisms | Integral lifts |
|---|---|---:|---:|---:|---:|
| Unary | 4, positive | 144 | 144 | 192 | 4 |
| Unary | 8, positive | 288 | 288 | 384 | 4 |
| Unary | 8, local only | 288 | 288 | 256 | 0 |
| Quaternionic | 2, positive | 240 | 480 | 384 | 8 |
| Quaternionic | 4, positive | 480 | 960 | 768 | 8 |
| Quaternionic | 4, local only | 480 | 832 | 512 | 0 |
| Quaternionic | 8, positive | 960 | 960 | 768 | 8 |
| Quaternionic | 8, local only | 192 | 192 | 128 | 0 |

The unary program reconstructs the group from pairs of Hermitian-orthogonal columns, verifies divisibility on the generators, and tests the required dilation shape. It checked every returned map against an independently generated signed-triple list. The quaternionic program scans every binary graph word, expands all signs of weight-four supports, adds the doubled axes, and compares its shell count with an independent quadratic-form enumeration. It prices orbit blocks by glue residue and orthogonality, verifies full matrices for every lifted map, and compares the resulting set to all signed triples on the source. At degree two it also tried *every* ordered pair by full matrices. In degrees 2, 4 and 8 there were respectively 32, 160, and 576 source elements of field norm three among 32, 448, and 4,480 signed triples before imposing the residue. Times were 0.33 and 3.96 seconds. [Unary output](../../../../code/research-audits/cm-packet-audit/peer-replays/unary.stdout.txt) · [Quaternionic output](../../../../code/research-audits/cm-packet-audit/peer-replays/quaternion.stdout.txt) · [Lifting theorem and test description](../../../SIMILITUDE_FROM_RESIDUE.md)

All three empty classes have a two-adically integral rational witness of exact field norm three. Both quaternionic witnesses reduce to weight seven; their denominators are 7 and 193. For the unary degree-eight negative control, in the binary quotient put c=X²+X⁶. Then c²=0 and the prescribed residue is (1+c)(1+cX)/(1+cX⁻¹)=1+c+c(X+X⁻¹), also of weight seven. Any integral coefficient vector with that parity has energy at least seven. The zero lift counts are therefore meaningful controls for empty residues and do not require a difficult negative decision on these inputs. [Unary witness and enumeration](../../../../code/experiments/norm_three_residue_lift.gp) · [Quaternionic witnesses and enumeration](../../../../code/experiments/quaternion_similitude_glue.gp)

In fact, for these particular unary and two-track coefficient metrics, a locally feasible residue of weight at most three always has a signed integral lift. Coefficient squared length modulo four forces weight three. In a two-plus-one lane split, vanishing of all nonconstant binary norm coefficients makes the two sites in the paired lane diametrically opposite; their cross terms then cancel exactly. With all three sites on one lane, each non-diameter lag must occur an even number of times among the three unordered pairs. Exactly one pair is a diameter, since two diameters cannot share a site. The other two pairs have equal unsigned lag, forcing the third site halfway along one of the two semicircles. Signs can be chosen to cancel the two nonconstant contributions. This elementary support argument depends on the standard coefficient presentation and multiplier three. The replays provide no timing evidence for acquiring an unspecified residue or marked automorphism group on a general hidden input.
