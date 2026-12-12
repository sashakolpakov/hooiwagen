# Acquiring a weak vector in a hidden high-distance code lattice

On **seven of eight fresh quaternary slopes**, the blind search found an original shortest vector, recovered one entire 64-axis track and constructed a pairing kernel equal to the entire hidden frame lattice \(F\). It explicitly listed both tracks on three of the eight before its deadline. Individual axes appeared in **zero** ambient Gram-LLL column or signed-pair rankings. The successful extra operation was saturating the scalar orbit of one reduced column and searching within that space.

An HNF basis of \(F\) can be highly nonorthogonal. Listing the axes requires finding its shortest vectors, or completing the recovered first track using the rank-one structure described below.

## Finite outcomes

All inputs had degree 64, integer dimension 128 and the same certified binary distance 20. Each denominator below includes timeouts. A grade-four proposal meets the sufficient approximation bound for the whole input. A higher-grade frame word is counted according to its actual hidden coordinates. Complete lists were checked for mutual orthogonality in the original public Gram and independently against the 128 hidden unsigned axes.

| Cohort | Raw column in the frame | Raw pair in the frame | Axis from a saturated orbit | Kernel equal to the whole \(F\) | Complete explicit list | Case timeouts |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Historical matrices | 3/3 | 2/3 | 3/3 | 3/3 | 1/3 | 2/3 |
| New scrambles of the old slope | 2/3 | 1/3 | 2/3 | 2/3 | 1/3 | 1/3 |
| Fresh quaternary lifts | **7/8** | **6/8** | **7/8** | **7/8** | **3/8** | **5/8** |

The raw column and pair grades below are the minima over all 128 columns and all 16,256 signed pairs, respectively. The next column gives the best proposal returned by the two bounded rank-64 searches. The last numerical column counts the distinct unsigned axes present in the saved result.

| Fresh lift | Least raw column | Least raw pair | Best orbit proposal | Explicit axes / 128 | Selector termination |
| ---: | ---: | ---: | ---: | ---: | --- |
| 0 | 16 | 32 | 4 | 64 | Terminal search timed out |
| 1 | 24 | 48 | 4 | 64 | Terminal search timed out |
| 2 | 32 | 72 | 4 | 128 | Completed |
| 3 | 60 | 64 | **52** | **0** | Completed |
| 4 | 24 | 48 | 4 | 64 | Terminal search timed out |
| 5 | 32 | 48 | 4 | 128 | Timed out after recording the full list |
| 6 | 32 | 96 | 4 | 64 | Terminal search timed out |
| 7 | 16 | 32 | 4 | 128 | Completed |

Lift five saved all 128 axes before its 60-second deadline. A separate multiplication of its saved matrix \(V\) by the public Gram verified \(VGV^T=4I\). Two fresh runs set their final public orthogonality flag before the deadline. Across the whole sample six selectors finished every scheduled step, and eight reached their case limit during terminal processing after completing all proposals and cuts.

## What the scalar orbits found

A nonzero physical seed lies in \(K^2\), for \(K=\mathbb Q(\zeta_{128})\). If exactly one coordinate track is nonzero, its rational scalar orbit is the entire track. Its intersection with the original lattice is exactly \(2R\) on that track, because the systematic slope is invertible modulo four. If both tracks are nonzero, multiplication by a nonzero field element preserves both, so the entire rational orbit contains **no** frame axis.

A separate post-selection audit checked this dichotomy on all 28 seeds. The least-column seed was pure on 12 of 14 inputs. The least-pair seed was pure on 9 of 14 and added no further input. **All 21 pure seeds belonged to the second, vertical track of the systematic graph.** The bounded search recovered all 64 unsigned axes in every pure orbit. None of the seven mixed orbits contains an axis. [Orbit audit and statuses](../code/experiments/hidden_frame_acquisition_orbit_audit.json)

The input convention matters. The systematic construction starts with explicit vertical frame columns and then applies three passes of elementary scrambling. One fresh rebasing of the old slope and one fresh slope defeated the proposals. Fresh lift three completed both orbit searches and all eight cuts. Its true ambient squared minimum is four. Its two mixed seed lines exclude the axes, so their minima are at least six by evenness. The best vector found in them had squared norm 52. Their exact minima were not enumerated.

Once an axis has been found, the other track admits a **deterministic polynomial-time completion**. Compute the rational orthogonal complement of the first axis's scalar orbit and intersect it with the original lattice using integer normal form. This module is the other \(2R\). Its squared Gram scaled by \(n/4\) gives the standard trace \(R\)-lattice. Theorem 1.5 of Lenstra and Silverberg constructs an isometry from the standard \(R\)-lattice in deterministic polynomial time. The image of 1 has original squared norm four. Rotating the two generators gives the full frame. The same theorem decides if a saturated seed line is pure under the gap: an isometry produces an axis, and a pure line is the required standard lattice after rescaling. Thus the twelve cases with an acquired axis have a classical mathematical completion. The measured implementation used capped LLL and pair sums for terminal pricing. [Lenstra and Silverberg, Theorem 1.5](https://arxiv.org/pdf/1706.07373#page=3)

## One cut and work counts

All 112 selected proposals completed their cuts. Of these, 79 were frame words by the hidden-coordinate test, and 21 had squared energy four. In all 12 successful cases the first raw LLL column already gave an empirically safe frame word, before any scalar-orbit search. The 97 distinct raw and joined kernels fell into two groups. All 54 with even Gram retained all 128 unsigned axes, while the other 43 retained zero. For every empirically safe proposal, adding \(2L\) gave precisely the predicted \(P_n=F+2L\). On 12 inputs the raw cut from an acquired axis also produced \(F\) itself. Public matrix arithmetic gave the expected index \(4^n\) and divisibility of the Gram by four. The independent audit checked every hidden axis and equality by index. The observed parity separation is a fact about these inputs.

Across the fourteen inputs, 14 ambient rankings, 28 saturated-line rankings and eight terminal rankings completed. They scored 4,608 columns and 470,528 signed pairs. Nineteen terminal PARI calls reached their seven-second limit, and eight case deadlines interrupted further terminal work. Of the 54 even distinct kernels, eight produced a completed ranking, 19 recorded a PARI timeout, seven were skipped by the per-arm cap, and 20 still awaited a completed terminal result when their case ended. All eight completed terminal rankings used a raw kernel and returned the whole frame. No joined kernel completed its terminal ranking under these limits. Total selector process time was 792 seconds across three workers.

An independent test of whether acquisition survives a change of input distribution would vary the scrambling family and binary residue with the proposals held fixed. A better within-line optimizer cannot supply an axis on the two mixed-seed failures. On the terminal timeouts, the selector already identified one track and the polynomial completion applies.

## Inputs, oracle and audits

The given basis hides the two coefficient tracks. Every selector subprocess receives only the two integer matrices \(G,J\) and an opaque case identifier. The source and all fourteen matrix pairs were frozen under SHA-256 `a8a489fa3532bc26fed96b2830b0d5d24987d0acd20524362f01338a226af31e` before any new search. Three historical controls reproduce the matrices for scrambles 314–316 exactly. Three new scrambles use the same slope. The other eight are distinct fresh quaternary slopes, each with its own new scramble, drawn from the lifts of one fixed distance-20 binary residue. For base slope \(f_0\) and \(\alpha=f_0\bmod 2\), the lifts are \(f_0+2z\) with \(\bar\alpha z+\alpha\bar z=0\) and \((1+\alpha)\cdot z=0\) over the binary field (here \(1+\alpha\) in the dot product denotes the bitwise complement). SHAKE256 supplies the free binary coordinates of the canonical linear system. All cases were retained. The scrambles use the same three passes of elementary row additions as the earlier replay. [Frozen protocol](../code/experiments/hidden_frame_acquisition_protocol.json) · [Public inputs](../code/experiments/hidden_frame_acquisition_inputs.json) · [Manifest](../code/experiments/hidden_frame_acquisition_manifest.json)

The C++ distance certificate exhausted 260,882,340 supports through weight 16 and verified a binary word with track weights 5 and 15. Two independent builds took 1.71 and 1.73 seconds locally. All fourteen cases inherit that certificate. Every lattice has exactly 256 signed norm-four axes. An off-frame word has even squared norm at least six. Thus **four is the sole nonzero squared grade certified in advance by this gap test**. A higher-grade word can happen to lie in the frame. Post-selection membership establishes that fact for a particular word. It gives no certified approximation guarantee for other words of that grade. The large-degree uniform-slope estimate is separate from these measurements. [Distance certificate](../code/experiments/hidden_frame_distance.cpp) · [Approximation reduction](HIDDEN_FRAME_APPROXIMATION.md)

For each input, PARI/GP supplied a Gram-LLL transform; the selector verified unimodularity and scored all 128 columns and 16,256 signed pairs in the original metric. The two best columns and the two best pairs each received a single cut attempt. The least-energy column and least-energy pair also seeded the saturated rank-64 line \(L\cap\mathbb Q[J]w\). Within each line the same bounded column/pair search supplied its two proposals. All squared-norm-four words encountered in a completed ranking were closed under the public \(J\) action.

A cut divides out the integer content of its vector. It forms \(K=\{x:\langle x,J^j w\rangle=0\bmod4,\ 0\le j<n\}\) and also tests \(K+2L\). A row-Hermite calculation on the pairing equations and \(4I\) gives a full kernel basis and its exact index. The program checks the restricted action and tests all entries of the new Gram for evenness. In each arm, up to two distinct even kernels enter a final LLL/column/pair search for roots of the halved Gram. Their original squared norm is four. A full-frame certificate consists of 128 unsigned, pairwise orthogonal vectors of squared norm four in the original Gram. Determinant and parity checks alone do not certify a cubic basis. All runs used three concurrent workers, a 60-second hard case limit, seven seconds per PARI call, and checkpoints preserving partial work.

Validation ran after selection. In the original hidden coordinates it checked every available proposal, all its content divisions and the retained frame axes for every completed kernel. For kernels containing all axes, it also verified the predicted ramified layer using the actual index, the hidden frame and the inclusion \((1-J)^sL\subseteq K\). No prospective candidate was adjusted using this information. Historical planted degree-eight traces separately exercise nontrivial content division. The selected unimodular-basis columns, their primitive signed pairs and primitive words in saturated lines all have coordinate content one. [Selection ledger and failed work](../code/experiments/hidden_frame_acquisition_selector.json) · [Independent evaluation](../code/experiments/hidden_frame_acquisition_evaluation.json) · [Earlier pairing checks](../code/experiments/hidden_frame_pairing_replay.py)

## Reproduction

The inputs and implementation were generated with Python 3.14.6, python-flint 0.9.0 and PARI/GP 2.17.4. Reproduction uses a new output directory; elapsed times and wall-budget outcomes depend on the machine and concurrent load.

```sh
c++ -O3 -std=c++20 experiments/hidden_frame_distance.cpp -o /tmp/hidden-frame-distance
/tmp/hidden-frame-distance
python3 -B experiments/hidden_frame_acquisition.py verify
python3 -B experiments/hidden_frame_acquisition.py run --output-dir /tmp/hidden-frame-replay
python3 -B experiments/hidden_frame_orbit_audit.py --output /tmp/hidden-frame-published-orbits.json
```

The final command audits the saved repository ledger. [Frozen experiment](../code/experiments/hidden_frame_acquisition.py) · [Separate orbit audit](../code/experiments/hidden_frame_orbit_audit.py)
