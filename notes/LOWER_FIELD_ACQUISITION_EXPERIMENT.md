# Frozen lower-field acquisition experiment — results

**The frozen rule fails on a fresh invariant metric on a nonprincipal rank-one lattice. Its true squared minimum is 100, while every selected child has minimum at least 109.** Exact linear algebra excludes all 64 shortest vectors from every selected subspace. All searches completed. This is a coverage failure of the specified rule.

The experiment also confirms a separate mechanism in the earlier work. One pair chart on the canonical nonprincipal example recovers an additional shortest-vector orbit by using a projected component above its first shell. That mechanism does not repair the fresh failure, whose shortest vectors lie outside the selected spaces altogether.

**Subsequent experiment.** A different input-generated rule using ramified sublattices repairs this particular failure. After freezing that rule and testing eight untouched metrics, it fails on five and adds no exact successes beyond ordinary LLL. The original experiment below remains unchanged. [Retrospective repair, prospective failures and precise obstruction](RAMIFIED_FLAG_HOLDOUT_EXPERIMENT.md)

## What was frozen

The selector receives only an integral Gram matrix and its marked cyclotomic action. Exact deterministic Gram-LLL supplies eight anchors, ordered by energy and then column index. In degree 32, let \(F=\mathbb Q(\zeta_8)\). Select each line \(Fa_i\), and every space \(Fa_i+F\zeta_{64}^{t}a_j\) for \(i\le j\) and \(0\le t<8\). Intersect these rational spaces with the input lattice, deduplicate exactly, and solve each resulting child under the original restricted metric. Child dimensions are at most eight. There are 296 attempts per input.

The per-child limit is 200,000 exact enumeration nodes, with 10,000,000 per input. The entire menu is processed even after a good vector is found. Source hashes, dependencies and all ten inputs were recorded before the fresh outcomes were read. The selector never reads the reference minima. [Frozen protocol](ACQUISITION_EXPERIMENT_PROTOCOL.md) · [Hash manifest](../code/experiments/acquisition_manifest.json) · [Selector](../code/experiments/lower_field_acquisition.py)

The corpus contains the degree-32 order-17 nonprincipal lattice at its canonical metric, its earlier failed-sampler metric, and four fresh invariant metrics on both that module and the free rank-one module. Fresh metrics have the form \(q(x)=q_0(x)+q_0(f_1x)+q_0(f_2x)\), with two dense ternary polynomials generated from fixed SHA-256 labels. All four declared seeds were retained. A separate PARI/GP proposal followed by exact rational enumeration certified each full parent minimum shell. [Corpus construction and reference solver](../code/experiments/acquisition_corpus.py) · [Public inputs](../code/experiments/acquisition_inputs.json) · [Certified shells](../code/experiments/acquisition_truth.json)

## Coverage and unsuccessful work

All energies below are squared lengths. “Completed children” counts distinct saturated subspaces. “Nonoptimal” means their exact minimum exceeds the parent minimum.

| Input | Parent minimum | Selected minimum | Completed children | Nonoptimal children | Enumeration nodes |
|---|---:|---:|---:|---:|---:|
| Nonprincipal canonical control | 3 | 3 | 183 | 0 | 14,911 |
| Nonprincipal failed-sampler control | 19 | 19 | 132 | 63 | 8,374 |
| Fresh nonprincipal, seed 0 | 88 | 88 | 181 | 133 | 11,329 |
| Fresh free, seed 0 | 38 | 38 | 36 | 0 | 2,468 |
| Fresh nonprincipal, seed 1 | 87 | 87 | 185 | 63 | 10,901 |
| Fresh free, seed 1 | 45 | 45 | 36 | 0 | 2,468 |
| Fresh nonprincipal, seed 2 | **100** | **109** | **212** | **212** | **13,884** |
| Fresh free, seed 2 | 43 | 43 | 36 | 0 | 2,468 |
| Fresh nonprincipal, seed 3 | 88 | 88 | 186 | 146 | 11,278 |
| Fresh free, seed 3 | 42 | 42 | 36 | 0 | 2,468 |

The 2,960 attempts produced 1,223 distinct completed children and 1,737 duplicates. There were zero exhausted searches. Of 80,549 enumeration nodes, 41,281 were spent in the 617 nonoptimal children. These counts exclude exact linear algebra and LLL work, which are included in elapsed time. [Complete evaluation](../code/experiments/acquisition_evaluation.json) · [All child records](../code/experiments/acquisition_selector.json)

**The eight initial LLL anchors already succeeded on every one of the nine successful inputs.** Singletons and pairs produced zero strict energy improvements and zero additional successful cases. A headline success rate of 9/10 would therefore give misleading evidence for the proposed lower-field acquisition mechanism.

The canonical control has sixteen signed cyclotomic orbits of shortest vectors. Anchors and singletons recover four, and pairs recover five. Each other input has one orbit. Three of the four fresh nonprincipal metrics move the entire minimum shell outside the canonical shell of energy three. Their minima have canonical energies five, three, four and four, respectively. The tests therefore exercise changed geometry, although the four free cases remain easy.

The selector took 12.79 seconds in total in the recorded local run. Independent certification used 5,755,676 enumeration nodes and 81.76 seconds, including its preliminary proposal work. Proposal-internal nodes are unavailable. Different algorithms and one certified selector failure make these timings unsuitable as an exact-SVP speedup claim.

## The failure survives two straightforward enlargements

For fresh-nonfree-2, the eight anchor energies are \(109,115,117,117,117,117,122,128\). Its 64 global minimizers form one signed cyclotomic orbit. Independent rational-span membership tests exclude every one from all 296 attempted spaces, comprising 212 distinct spaces. This check uses exact annihilating equations and is independent of child optimization.

Two explicitly retrospective diagnostics also exclude the full shell. Using all 32 deterministic LLL basis columns produces 4,256 attempts and 3,279 distinct quartic subspaces, with no hit. Keeping eight anchors and doubling the subfield degree produces 152 attempts and 94 distinct spaces, also with no hit. These are separate enlargements, not a test of their combination. In each of the original eight anchors' relative power bases, every global minimum occupies all eight quartic coefficient slots. [Exact exclusion data](../code/experiments/acquisition_span_exclusion.json) · [Independent replay](../code/experiments/acquisition_span_exclusion.py)

Increasing enumeration depth inside these children cannot help. The missing vectors are outside their rational spans. The result rejects this menu and the two tested enlargements. It does not rule out every input-generated lower-field construction.

## Where later child shells actually matter

A parent minimizer inside a saturated child always minimizes the original restricted metric on that child. The meaningful higher-shell question concerns projected components, or children carrying a different metric.

On the canonical nonprincipal control, one retained pair chart adds precisely the fifth recovered orbit. Both projected image lattices have minimum three. The mixed representatives have component energies \((3,4)\) or \((4,3)\), hence grades \((1,2)\) or \((2,1)\). The cross contribution is \(-4\), giving parent energy three. Restricting both projected components to their first shells loses exactly that additional orbit in the frozen charts. The baseline already retains a different parent minimum.

The diagnostic inspected all 557 completed independent pair charts attaining a parent minimum, accounting for 7,200 chart–word incidences. Only that canonical chart had mixed minimizers. Separate established delayed-matching controls require projected grades two, four and eight even to retain one parent minimum, at dimensions 16, 32 and 64. Those controls validate the diagnostic and remain separate from frozen-selector coverage. [Projected grades, proof and replay](ACQUISITION_PROJECTED_GRADES.md)

## Consequence for the next research step

The current evidence supports pursuing acquisition of new directions or genuinely coupled multi-component constraints. It supplies no coverage argument for combining a small number of LLL field lines. More anchors alone and the tested larger subfield alone both fail on the saved counterexample. More shell enumeration inside the original menu cannot change its coverage.

Any successor rule should first explain, from the public input alone, how it admits a minimum on fresh-nonfree-2. It must then handle the delayed-matching controls without imposing an unproved first-shell cutoff. Its analysis must charge construction, unsuccessful branches and descendant sizes. The repository's existing search-from-value and reconstruction reductions remain available once such acquisition is proved. This experiment provides a concrete rejection test for that missing step.

## Reproduction

Python requires SymPy and python-flint. The independent reference solver also requires PARI/GP. Run from the repository root. The reference step recertifies all ten shells and typically takes longer than the selector. Replays overwrite result files, including timings, while the frozen sources and input manifest remain unchanged.

```sh
python3 -B experiments/run_acquisition_experiment.py
python3 -B experiments/acquisition_corpus.py --output experiments/acquisition_truth.json
python3 -B experiments/acquisition_evaluation.py
python3 -B experiments/acquisition_span_exclusion.py --output experiments/acquisition_span_exclusion.json
```

The projected-grade replay command is in [its diagnostic note](ACQUISITION_PROJECTED_GRADES.md). The complete measured run is already saved in the linked JSON artifacts. The manifest field `fresh_outcomes_read: false` records the status at freezing, before those results existed.
