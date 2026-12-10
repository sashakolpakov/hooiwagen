# Historical construction plan for the Advent 2026 quantum manuscript

**Historical editorial/dependency report, 10 December 2026.** This preserved plan describes the earlier marked-line introduction and the state of the manuscript at its initial inspection. The current [introduction](INTRODUCTION.md) uses rational-unit descent and ordinary feature dimension P for homogeneous rational metric families. The [classical foundations](CLASSICAL_FOUNDATIONS.md) and [Gaussian/class-state](GAUSSIAN_CLASS_STATE.md) proof chapters have since been drafted; subgroup recovery, integral decoding and short-dual acquisition remain unfinished. Statements below about missing chapters or the marked route are historical planning statements, not the current completion status. The requested byline is **Alexander Kolpakov — Advent 2026**. No unrestricted exact-SVP theorem is claimed.

## 1. What exists and what does not

The published `manuscript/exact-decoding.tex` is *Small Carries, Large Moduli*, dated 5 December 2026. Its abstract concerns power gadgets, measured dyadic ideal families, sparse principal generators, hardness boundaries and uniform graph families. Its initial lattice/HNF/SNF explanation and original-coordinate conventions are reusable background. It is not the new Advent quantum article. Current `manuscript/GUIDE.md` explicitly states that general fixed-rank exact SVP remains open and that the reference volume imports external algorithms. No Advent-dated manuscript or class-state/Simon/Regev decoder chapter was found in the manuscript source search.

`manuscript/dyadic-decoding/hidden-window.tex` gives a real conditional algorithm and mathematical proof, but calls primary Corollary9.9 for the canonical filtration. It cannot substitute for a self-contained explanation of the ordinary integral-lattice quantum algorithm now used in our metric-to-line pipeline. The rest of the manuscript's quantum mentions are theorem applications, reductions, or scope descriptions rather than a Part1 proof.

The complete [primary PDF](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) was inspected in the working source tree, SHA256 `7b71950d47bea41760b3e32908c7f90f470074d2d8e289c5daec01c139559b22`, matching the tracked `research_sources/UPSTREAM_SOURCE.json`. It is publicly pinned at commit `487d55985d80f85f6b749248c513ec43eae38336` of `anthropics/formal-math`. The publication checkout contains the manifest and audit receipts but **does not contain** `research_sources/formal-math/`; its old local-PDF links therefore are not a bundled manuscript dependency. A later manuscript package must either include an explicitly reviewed exposition or retain a genuine external citation; a manifest alone is not the quantum proof.

Historical readable primary extraction: SHA256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`. No new formal verification was run. Proof auditor confirms that the recent integral-core and product-line notes expose exact interfaces, not a second standalone proof of all quantum internals.

## 2. A minimal mathematical spine that can be written now

Use a separate article rather than silently enlarging the scope of the existing classical paper. The companion draft supplies an abstract, input model, conditional main theorem, and a direct proof of the new classical/arithmetic composition. Its order is:

1. Original lattice, artificial scalar extension and actual tag module. Explain why taking an integer span does not make every span element an original word.
2. Full Veronese and compressed odd-power tags. Give vector Newton acquisition, the Bezout retraction, and exact projective readers. Distinguish full mixed coordinates from the compressed dictionary; price the numerical degree and every coordinate.
3. Integral local product below two. Prove that the orbit covolume is a positive integer and hence one; explain why this gives an orthogonal summand.
4. Ordinary quantum summands to marked lines. Prove mark closure, rank-n filtering, the at-most-P bound and off-completeness soundness. Original word recovery is classical thereafter.
5. Two-form integral metric acquisition. Compute the exact weight lattice, construct the two-dimensional integer hull, and use monotonicity plus log-concavity to preserve every individual success. This is a finite bank, not an oracle for the unknown successful metric.
6. Compose every branch and its failure/height costs. State the coverage premise separately and prominently. A source-derived cone must protect a minimum; completeness of metric search does not prove that it does.

Reusable reviewed sources are the published `INTEGRAL_VALUE_METRICS_AND_PART_ONE_UNIMODULAR_TENSOR_SECTIONS.md`, `PRODUCT_SMALL_MARKED_LINES_AND_DIRECT_ORIGINAL_WORD_RECOVERY.md`, `TWO_WEIGHT_INTEGER_HULLS_HIT_EVERY_PRODUCT_SMALL_TAG.md`, and `FULL_GALOIS_VALUE_PRIMITIVITY_AND_RECURSIVE_ORIGINAL_SECTION_READOUT.md`, together with the then-private [Veronese](../../research-audits/global-unconditional-audit-2026-12-06/FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md) and [odd-power](../../research-audits/global-unconditional-audit-2026-12-06/COMPRESSED_ODD_POWER_TAGS_PRIMITIVITY_AND_PROJECTIVE_READOUT.md) notes, whose reviewed successors accompany this working manuscript. The few-weight convex trace theorem and normalized-radius theorem are useful later chapters; neither is required to prove the smaller two-cone main composition.

The clean first main theorem is therefore: **a fully priced source-derived portfolio of admissible two-form cones yields an exact original minimum if one cone has one integral metric protecting one minimum by the strict local product bound**. That premise is the current mathematical target, not a fact hidden in the abstract. The classically recognizable sign-Gram family is a transparent control, with bounded normalized minimum, and should be presented only in that role.

## 3. The missing quantum chapters, with exact primary targets

The final article cannot say “apply the decoder” and still claim to explain the full quantum step. The following blocks are the minimum needed for the Part1 route; they can be drafted and audited independently before integration.

| New chapter | Required construction and proof | Primary locus |
| --- | --- | --- |
| Quantum conventions and finite registers | Uniform finite gate model, controlled arithmetic, reversible computation, finite precision, clean ancillas, norm versus statistical error; state exactly which standard circuit facts are taken as background. | AppendixA.3, DefinitionA.8, FactA.10; exact encodings in AppendixC |
| Gaussian states and class-state preparation | Derive finite Gaussian preparation and truncation; compute tuple HNF reversibly; retain the HNF multiplier register; prove injectivity needed to erase the original tuple; give the actual state and its normalization/error. | AppendixA.4 LemmaA.11; Section3, especially Lemma3.3, Theorem3.5 and Proposition3.8 |
| The 2-group hidden stabilizer | Define the finite group and central series; prove the hiding/stabilizer property; give the subgroup-state conversion, Simon sampling and lifting procedure, with copy and error counts. No generic hidden-subgroup oracle is available here. | Section2.2; Section4, Proposition4.4, Corollary4.6, Lemmas4.8–4.9, Algorithm4.10, Theorem4.11 |
| Valid ordinary unimodular summands | Convert group output to rational projections, test p²=p=p-adjoint and pJ-dual subset J exactly, split atoms, and prove every output remains valid even if incomplete. Track why maximum-list repetition amplifies completeness. | Proposition2.3; Section5, Table5.1, Theorem5.2 and Corollary5.3 |
| The actual bounded-distance decoder | Construct the one-higher-dimensional integral embedding for a dual-coset target; treat a general rational target by the explicitly priced sublattice/cosets and rounding. Prove the strict distance-one-half convention and every-output safety. | Section6, Lemma6.1 and Proposition6.3 |
| Bootstrap from the original Gram | Show how the decoder gives dual Gaussian samples with the exact width and state error; obtain independent short dual vectors; run integer rescalings from the submitted dual basis until the advice bound holds. This resolves the apparent dependence of decoder preparation on short advice. | Section7, Lemma7.1, Propositions7.3–7.5, Section7.3; ConstructionB.1 and PropositionB.2 |
| Complete bit, copy and failure budget | Charge all numerical parameters, advice heights, finite-register cutoffs, repetitions, and reversible arithmetic; derive T(D,beta) with a fixed exponent on original bits. Explicitly separate Las Vegas advice from bounded-error list completeness. | Table5.1/Lemma5.1, Section7.3, Section8, AppendicesA–C |

Primary PDF page map: Part1 is pp14–40; isometries/summands pp22–24; class states pp25–27; subgroup computation pp28–31; summands pp32–34; decoding pp34–36; Gaussian/bootstrap pp36–39; Gaussian-state and reversible-circuit preliminaries pp247–253; Regev quantum step pp253–255; exact encoding and height conventions pp255–260. The manuscript should use the printed page labels as well as theorem numbers to avoid extraction offsets.

If “full decoder” also means the **closed absolute radius-one list decoder** used in other audit routes, add an explicit chapter proving Proposition27.1 and Corollary27.2 from the half-radius machinery, including the boundary treatment, actual list-size bound and precision. Its primary pages are176–178; Theorem26.1 states the final interface. If its Gaussian sampling consequence is used, include Section28 and its own normalization/width argument. These are not needed to justify our present product-small marked-line theorem, which uses1.4(a,d). They must not be conflated with sampling an arbitrary normalized cold shell.

The native-rank canonical-filtration construction in Parts2–3 and the general orthogonal-isometry algorithms in Part5 are not on this minimal dependency chain. Including them as if needed would expand the article considerably and obscure the new ordinary high-rank route. A later chapter may state their separately proved applications with exact scope.

## 4. Concrete drafting and review sequence

First freeze and independently review the introductory/formal theorem draft and the definitions of normalized trace, actual tag module, integral metrics and coverage. Expand its Sections2–3 into complete lemmas, reusing the reviewed proofs without private shorthand or audit-status prose. Next write the quantum conventions and Gaussian-state chapter together; its error parameter is the interface used by the class-state chapter. Then write the stabilizer and summand chapters with an explicit dependency table and the exact Table5.1 parameter choices. Complete the decoder and bootstrap chapters before presenting Theorem1.4 as established inside the article. Finally write the two-weight bank chapter with the actual integer-hull pair algorithm, or label that algorithm as an external classical theorem if a narrower notion of self-containedness is agreed. The present draft imports it and does not conceal that fact.

At integration, check one full end-to-end budget: original G and chosen tag -> exact Gamma -> integral weight lattice -> all bank metrics -> short-dual advice -> valid summands -> marked-line closure -> every original reader -> least verified original energy. All original bit lengths and the number of metrics appear in that single budget. A successful output is physically verified; completeness and minimum status remain probabilistic under the stated coverage premise. There is no certificate of all-input coverage in a failed run.

A mathematics PhD needs a short worked symbolic example of an integral rank-one summand, a two-dimensional weight wedge, and the common-pivot projective reader before the general theorem. These can be written analytically from the already proved sign-Gram control; no experiment or new asymptotic family is necessary. Full-scale implementation and timing are separate work.

The manuscript cannot truthfully become an unrestricted exact-SVP paper merely by filling in these exposition gaps. It can become a self-contained proof of the stated metric-search and exact-readout theorem. An unrestricted claim requires a new proof of the one-minimum coverage premise for an acquired portfolio on every target input.

## 5. Scope of this inspection and exact file identities

Freshly read: current manuscript README and GUIDE; beginning of `exact-decoding.tex` through its model/background; `hidden-window.tex` through the principal proof and its first extension; the manuscript search results for quantum/class-state/Simon/Regev/Advent terms; primary1.4 and1.2 in full, primary5.1–5.2 and7.3 in full, and the operative AppendixA/B and Section27 setup excerpts for this construction map. This is not a new full audit of all primary quantum chapters. The reviewed new tag notes and all their exact classical arguments have separate FULL receipts. Proof auditor independently confirms no known separate standalone Part1 exposition in the current project.

Pinned manuscript files in the clean publication checkout at e9ee4d284d753d7dd3c3ad2163899b561faf4b42:

* `manuscript/exact-decoding.tex`: SHA256 `185bbf621ac5318e3f79b972acb2d784ce0adb2bd4657c2b66443c3143551aae`.
* `manuscript/GUIDE.md`: SHA256 `9fe57158228e2e68a428499cd9520984e7b9cb4895976d8e4e102a8d89006cc4`.
* `manuscript/dyadic-decoding/hidden-window.tex`: SHA256 `c836c641584183dd5e2b58b9462bd2e8a0f6558b284f7376016bdf13ee1f148a`.
* `research_sources/UPSTREAM_SOURCE.json`: SHA256 `28b9c9059f07d6ca993b25308c6f00e71a981f440e730b215fc46568fbc49425`.

This report records an editorial inspection rather than a completed quantum proof. Its historical file identities and review scope are preserved; subsequent chapter drafting is identified in the current-status preface.
