# Which child grades produced a shortest vector?

On the degree-32 canonical order-17 control, the eight anchors and their singleton charts recover four signed rotation orbits, or 256 of the 1,024 shortest vectors. The frozen pair menu recovers a fifth orbit. **Every recovered representative of this additional orbit requires a second-shell component in the retained pair charts.** The pair stage leaves the best energy at three. On the eight fresh metrics, it recovers no shortest vector with two nonzero projected components. [Frozen protocol](ACQUISITION_EXPERIMENT_PROTOCOL.md) · [Recorded selector output](experiments/acquisition_selector.json) · [Independent parent shells](experiments/acquisition_truth.json)

For two independent field lines let \(X=[A\ B]\) consist of their power-basis columns in the original lattice coordinates. The selected integral child is \(C=(F a\oplus F b)\cap\mathbb Z^D\). A parent minimizer lying in \(C\) necessarily minimizes the original metric on \(C\). The grade test instead takes the two projections of \(C\) along its field-line summands and uses the original metric on each image. These projections may be oblique. A grade is a distinct positive squared energy of the image lattice, ordered from its minimum. Grade zero denotes a zero component.

If the columns of \(H\) form an integral basis of the row lattice of \(X\), then \(Xc\) is integral exactly when \(c\in H^{-\mathsf T}\mathbb Z^{2m}\). Each coordinate projection of this dual lattice gives the complete corresponding image, including any fractional coordinates introduced by saturation. Row and column Hermite forms compute the bases exactly. Rational sphere enumeration uses an independent limit of 200,000 node visits per component ball.

The first completed independent pair at the pair-stage best was trial 9 (zero-based) on all ten inputs. It was the pair formed by the first anchor and its first scalar rotation. All sixteen tied vectors in each such chart lay on its two axes, with grade pairs \((1,0)\) and \((0,1)\). In nine cases the independent parent shell confirms all sixteen as global minimizers. In the remaining case, fresh-nonfree-2, the chart achieves 109 and the parent minimum is 100. There were zero strict pair-stage energy improvements in this experiment.

A separate post-run scan took all unique completed independent pair charts whose exact minimum equalled the independently certified parent minimum. It tested membership of every gold word in each chart and checked its count against the child solver's tie count. The resulting 557 charts contributed 7,200 chart–word incidences. Only trial 292 on the canonical order-17 case had mixed vectors. Its two lines came from zero-based anchors \((7,7)\) with shift \(t=4\). Of its 32 shortest words, sixteen had both components nonzero. Both projected lattices had squared minimum three. Eight mixed words had component energies \((3,4)\), and eight had \((4,3)\). Their summed parent energy was three, including the cross term. The first 100 mixed incidences in fixed case, trial and lexicographic word order were eligible for grading. All sixteen existing incidences were graded, using 78 enumeration nodes in total. Their full scalar rotations give exactly the 64 additional shortest vectors, disjoint from the anchor and singleton closures. None of the other winning charts contained a member of this orbit on a pure line. Keeping the singleton successes and restricting mixed pairs to first-shell components would return only the four baseline orbits. The comparison uses each saturated subspace's actual retained representative from the frozen run. [Exact projected grades and closure counts](experiments/acquisition_projected_grades.json)

The established delayed-matching family supplies a separate control. Every winning pair requires projected grade two, four or eight at parent dimensions 16, 32 or 64 respectively. The corresponding projected minima, winning component energies and parent minima are \((33,34,68)\), \((129,132,264)\) and \((513,520,1040)\). These are examples in which later grades are required even to find one minimizer. [Family and proof](CONDUCTOR_SQUARE_ROOT_LIFTS.md#how-late-the-first-compatible-pair-can-occur) · [Independent finite join](experiments/conductor_partner_depth.py)

Run the following command from the repository root to regenerate the diagnostic. The elapsed scan time varies by machine. [Diagnostic code](experiments/acquisition_diagnostics.py)

```sh
python3 -B experiments/acquisition_diagnostics.py \
  --inputs experiments/acquisition_inputs.json \
  --selector experiments/acquisition_selector.json \
  --truth experiments/acquisition_truth.json \
  --delayed-controls --mixed-gold-scan \
  --output experiments/acquisition_projected_grades.json
```
