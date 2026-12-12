# Ramified acquisition — retrospective repair and frozen holdout

**The ramified-layer rule repairs the original counterexample, but fails on five of eight untouched metrics.** It finds a true minimum on exactly the three new inputs already solved by ordinary LLL. Its one further energy improvement still misses the true minimum. All selector runs and independent reference certifications completed within their declared limits.

This follow-up tests the proposal in [ramified_flag_acquisition.py](../code/experiments/ramified_flag_acquisition.py). It is separate from the [original frozen pair-space experiment](LOWER_FIELD_ACQUISITION_EXPERIMENT.md). Neither original results nor original frozen sources were changed.

## The proposed rule and the successful repair

Write \(\pi=1-\zeta_{64}\). From the public integral Gram matrix \(G\) and marked action \(J\), construct HNF bases of \(L_j=\pi^jL\), for every \(0\le j<32\). Apply the same deterministic Gram-LLL convention to each restricted Gram. Choose the column of least original energy across all levels, breaking ties by the earliest level. Return its span under \(J^8\), a quartic field line. The reference minimum is read only afterward for evaluation.

The selected vector is found by full-dimensional LLL before the lower-field line is constructed. The procedure has polynomial arithmetic cost but supplies no general certificate that its returned vector is shortest.

On the original ten inputs, an independent replay agrees exactly with the proposer. Nine succeed at level zero. On the original missed nonprincipal seed two, level zero gives 109 and levels three and four give the certified minimum 100. The selected quartic line contains eight of the 64 global minimizers.

Exact membership gives a concrete explanation for this repair. All 64 minimizers survive through level four. By level three all eight original anchors have disappeared; by level four all 32 original LLL columns have disappeared. The new restricted reduction therefore sees a different lattice that still retains every minimum. At level five no global minimizer remains. This explains the available opportunity, without proving that LLL must exploit it. The retrospective replay used 320 full-dimensional reductions, 308 of whose best columns were nonoptimal, and 110.09 seconds locally. [Independent structural audit](RAMIFIED_FLAG_MEMBERSHIP_AUDIT.md) · [Measured retrospective replay](../code/experiments/ramified_flag_acquisition_audit.json)

## Untouched inputs and frozen evaluation

Before reading new outcomes, we froze the selector source and all eight nonprincipal inputs at seeds four through eleven of the original invariant-metric generator. The selector source hash is `4c1d905d6452bcd9d4947e36bd8fca3a3281cb9fcf6ca2d12316bdba7e38c646`. Every seed was retained. The manifest fixes 150 seconds per selector input and 5,000,000 certification nodes plus 150 seconds per reference input. The reference worker does not inspect selector output. [Frozen manifest](../code/experiments/ramified_flag_holdout_manifest.json) · [Public inputs](../code/experiments/ramified_flag_holdout_inputs.json) · [Reference corpus](../code/experiments/ramified_flag_holdout_corpus.json)

| Fresh nonprincipal seed | Certified minimum | Ordinary LLL | Ramified rule | Best level | Last level retaining a minimum |
|---|---:|---:|---:|---:|---:|
| 4 | 115 | 115 | 115 | 0 | 0 |
| 5 | **93** | 109 | **109** | 0 | 0 |
| 6 | **90** | 99 | **92** | 5 | 3 |
| 7 | **88** | 94 | **94** | 0 | 0 |
| 8 | **79** | 84 | **84** | 0 | 0 |
| 9 | 69 | 69 | 69 | 0 | 0 |
| 10 | **85** | 98 | **98** | 0 | 0 |
| 11 | 87 | 87 | 87 | 0 | 0 |

Each reference shell contains exactly 64 vectors in one signed cyclotomic orbit. Each successful output line contains eight of these vectors. Every failed output line contains zero. The public matrices, original energy checks, line membership counts and complete shell data are saved. An independent checker verifies all 512 shell-vector energies and reconstructs line membership from pivot coordinates. [Evaluation](../code/experiments/ramified_flag_holdout_evaluation.json) · [Selector records](../code/experiments/ramified_flag_holdout_selector.json) · [Independent shells](../code/experiments/ramified_flag_holdout_truth.json) · [Independent membership check](../code/experiments/ramified_holdout_membership_audit.json)

All 256 full-dimensional LLL reductions completed, scoring 8,192 basis columns. In 253 reductions, even the best column was nonoptimal. This is a count of unsuccessful LLL outputs, not a claim that all 253 restricted lattices lack global minimizers. In particular, seed six retains its full shell at levels zero through three, but LLL misses it at each level. Its improved output at level five already lies in a lattice containing no global minimum.

On seeds five, seven, eight and ten, all true minima lie outside \(\pi L\). Every positive ramified layer therefore excludes every minimum. Returning a column from a deeper layer cannot repair the root failure on those inputs. This does not exclude a different rule that constructs and saturates rational spans from such columns; the tested rule returns one particular line, and its line misses the entire shell in each failure. These four cases expose a different obstruction from the original seed-two repair.

The selector took 101.37 seconds in the recorded run, including worker startup. Independent reference certification used 10,130,208 nodes and 170.12 seconds, including proposal work. No case was censored. Runs shared a machine with other work, so these timings describe the recorded workload and do not establish a performance advantage. The reference method certifies complete shells; the selector produces candidates.

## Research consequence

The repair supplies a useful operation for changing the available short representatives. Its prospective test supplies no additional exact-SVP successes beyond ordinary LLL. Increasing depth cannot address the four cases whose minima are already outside the first proper layer. Nor can a deeper search recover the seed-six minimum after level three.

A new acquisition argument must handle the nonzero residue classes discarded by \(L\supset\pi L\), or construct other minimum-containing directions. If it uses affine residue branches, it must bound the total work over those branches and over subsequent levels. At fixed ring rank \(r\), one step has only \(2^r\) residue classes, but the full period through \(2L\) has \(2^{rn}\). The small branching factor alone gives no quasipolynomial bound. The projected higher-shell obligation from the earlier experiment also remains.

There is a separate general limitation. At ring rank \(r\), the index is \([L:L_j]=2^{rj}\), so the squared determinant scale changes by \(2^{2j/n}\). On a layer retaining a minimum, its normalized minimum decreases by a factor below four over the nonredundant period \(j<n\). Thus this flag alone cannot move a family of linear normalized minimum into a fixed determinant-ratio regime. [Derivation](RAMIFIED_FLAG_MEMBERSHIP_AUDIT.md#a-limitation-of-determinant-based-explanations)

The results distinguish a real retrospective repair, five new certified failures, and a precise missing mechanism. They establish no uniform coverage theorem. All tests remain in degree 32 on one nonprincipal ideal class with changing invariant metrics.

## Reproduction

The selector requires Python with SymPy and python-flint. The independent reference also requires PARI/GP. Run from the repository root. The scripts verify frozen sources and input hashes; replays overwrite measured outputs and timings.

```sh
python3 -B experiments/run_ramified_flag_holdout.py
python3 -B experiments/ramified_flag_holdout_reference.py
python3 -B experiments/evaluate_ramified_flag_holdout.py
```

The original ten-case proposal can be replayed separately with `python3 -B experiments/ramified_flag_acquisition.py --compare`. The independent membership audit has its own [replay](../code/experiments/ramified_flag_membership_audit.py).
