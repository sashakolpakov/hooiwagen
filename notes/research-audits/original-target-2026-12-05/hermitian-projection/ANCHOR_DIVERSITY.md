# Signed scalar orbits among the eight frozen anchors

On the original 100-versus-109 counterexample, the eight anchors represent **six distinct signed scalar orbits**. Their orbit sizes within the eight are 3, 1, 1, 1, 1 and 1. Four anchors have squared length 117. One belongs to a separate orbit, and the other three are columns 8, 11 and 24 of the saved Gram-LLL basis, with columns 11 and 24 equal respectively to J³¹ and J³ times column 8. The singletons have energies 109, 115, 117, 122 and 128. Column numbers are zero-based. This input yielded 3,841 distinct quartic lines, each priced exactly; their best value was 109. [Frozen case](../../../../code/research-audits/original-target-2026-12-05/hermitian-projection/cases/fresh-nonfree-2.json) · [Full orbit comparisons](../../../../code/research-audits/original-target-2026-12-05/hermitian-projection/ANCHOR_DIVERSITY.json)

Of the **15 failed cases**, 13 had anchors from multiple signed orbits, seven had at least six orbits, and two already had eight distinct orbits. The latter cases were `fresh-nonfree-8` (84 versus 79) and `pullback-nonfree-3` (113 versus 105). Selecting the first eight orbit-distinct Gram-LLL columns in the same frozen energy order would select exactly the same eight on both inputs and would retain both counterexamples. Only two failures, `pullback-nonfree-7` and `hermitian-nonfree-15`, used a single orbit. Four single-orbit cases attained the ambient minimum, all in the free historical controls. [Frozen case comparisons](../../../../code/research-audits/original-target-2026-12-05/hermitian-projection/evaluation.json)

If all anchors in a rank-one case are rotations of one word, every single product aⱼaₗ/aₖ is another rotation of that word. The two-term part of the frozen menu also forms sums and differences of such rotations and can still produce other quartic lines. The orbit diagnostic identifies this degeneracy exactly on those six inputs. It leaves the numerical performance of alternative selections open on inputs where the anchor set would actually change.

## All 32 cases

The diagnostic reads the saved eight anchor vectors and the integral matrix J. For each first unseen anchor a it lists all 2n integer vectors Jʰa, checks they are distinct and return to a, and identifies later anchors by equality of all coordinates. Since Jⁿ = −I this enumeration includes both signs. Every recorded equality and original Gram energy was checked directly. This is a post hoc read of the existing inputs and outputs. [Input matrices](../../../../code/research-audits/original-target-2026-12-05/hermitian-projection/inputs.json) · [Per-anchor representative, power and LLL column](../../../../code/research-audits/original-target-2026-12-05/hermitian-projection/ANCHOR_DIVERSITY.json)

| Input | Distinct orbits | Anchor counts in those orbits | Best anchor and menu | Ambient minimum |
|---|---:|---|---:|---:|
| order17-base | 4 | 5, 1, 1, 1 | 3 | 3 |
| order17-failed-sampler | 3 | 4, 3, 1 | 19 | 19 |
| fresh-nonfree-0 | 6 | 3, 1, 1, 1, 1, 1 | 88 | 88 |
| fresh-free-0 | 1 | 8 | 38 | 38 |
| fresh-nonfree-1 | 4 | 4, 2, 1, 1 | 87 | 87 |
| fresh-free-1 | 1 | 8 | 45 | 45 |
| fresh-nonfree-2 | 6 | 3, 1, 1, 1, 1, 1 | 109 | 100 |
| fresh-free-2 | 1 | 8 | 43 | 43 |
| fresh-nonfree-3 | 5 | 4, 1, 1, 1, 1 | 88 | 88 |
| fresh-free-3 | 1 | 8 | 42 | 42 |
| fresh-nonfree-4 | 8 | 1, 1, 1, 1, 1, 1, 1, 1 | 115 | 115 |
| fresh-nonfree-5 | 6 | 3, 1, 1, 1, 1, 1 | 109 | 93 |
| fresh-nonfree-6 | 4 | 4, 2, 1, 1 | 99 | 90 |
| fresh-nonfree-7 | 5 | 4, 1, 1, 1, 1 | 94 | 88 |
| fresh-nonfree-8 | 8 | 1, 1, 1, 1, 1, 1, 1, 1 | 84 | 79 |
| fresh-nonfree-9 | 3 | 4, 2, 2 | 69 | 69 |
| fresh-nonfree-10 | 4 | 4, 2, 1, 1 | 98 | 85 |
| fresh-nonfree-11 | 4 | 3, 3, 1, 1 | 87 | 87 |
| delayed-grade-2 | 3 | 5, 2, 1 | 68 | 68 |
| delayed-grade-4 | 4 | 4, 2, 1, 1 | 264 | 264 |
| pullback-nonfree-0 | 6 | 2, 2, 1, 1, 1, 1 | 102 | 102 |
| pullback-nonfree-1 | 6 | 2, 2, 1, 1, 1, 1 | 96 | 96 |
| pullback-nonfree-2 | 7 | 2, 1, 1, 1, 1, 1, 1 | 89 | 77 |
| pullback-nonfree-3 | 8 | 1, 1, 1, 1, 1, 1, 1, 1 | 113 | 105 |
| pullback-nonfree-4 | 6 | 3, 1, 1, 1, 1, 1 | 74 | 66 |
| pullback-nonfree-5 | 5 | 3, 2, 1, 1, 1 | 118 | 110 |
| pullback-nonfree-6 | 3 | 5, 2, 1 | 118 | 116 |
| pullback-nonfree-7 | 1 | 8 | 126 | 114 |
| hermitian-nonfree-12 | 6 | 3, 1, 1, 1, 1, 1 | 126 | 122 |
| hermitian-nonfree-13 | 2 | 7, 1 | 128 | 114 |
| hermitian-nonfree-14 | 5 | 3, 2, 1, 1, 1 | 94 | 94 |
| hermitian-nonfree-15 | 1 | 8 | 109 | 105 |
