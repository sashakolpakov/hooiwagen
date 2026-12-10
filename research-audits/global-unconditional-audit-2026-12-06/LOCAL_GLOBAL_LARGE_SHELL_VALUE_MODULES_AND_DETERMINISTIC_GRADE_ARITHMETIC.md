# Local-to-global shell modules and deterministic grade arithmetic

Analytical corollary, 10 December 2026. This records a consequence of the [higher-degree theorem](HIGHER_DEGREE_HARMONIC_CUBES_AND_EXACT_LARGE_EVEN_SHELL_VALUE_MODULES.md), denoted higher-degree109 below. Actual word construction proves the module formula, but coefficient-only evaluation of that formula does not construct grade-specific words. This distinction supplies a deterministic arithmetic interface, including a reversible version on a bounded grade register. It supplies neither shell counts nor a shortest-vector or normalized-state algorithm.

## 1. The exact local-to-global formula

Retain the complete hypotheses and conventions of higher-degree109: an actual integral basis of a positive integral unimodular lattice L of dimension D, basis lengths at most B0, numerical d>=1, and D>=max(16,2d+12). Let Phi_d be the full ordinary monomial vector of width K=binomial(D+d,d), let C_(g,d) be its saturated integer moment kernel with tr_G A_j=g A_(j-2), and put m=m_d from that theorem and R0=8m^2. In the finite feature group (Z/m)^K define

    H_r=span_(Z/m){Phi_d(z) mod m:z in L/R0L, q(z)=r mod R0}.

For every even integer g at least the acquired threshold G_d, the ACTUAL integral value module is exactly

    V_(g,d)={v in C_(g,d):v mod m belongs to H_(g mod R0)}.        (1)

For the forward inclusion reduce actual shell words modulo R0. For the reverse inclusion, the residue-transfer proof in109 gives generators of H_(g mod R0) represented by full m-classes locally compatible with q=g. The large-grade constructor supplies actual words of grade g in those classes. Thus for any v on the right, subtract an integer combination of their true Phi_d-values to kill its residue modulo m. The remainder belongs to C_(g,d) and to m times the ambient feature lattice, hence to m C_(g,d) because C is saturated. The harmonic-cube theorem puts that remainder in the actual shell module. This proves (1).

The finite subgroup depends only on G modulo R0, the grade modulo R0, and the written feature map in the chosen original coordinates. The other factor in (1) keeps the EXACT original energy contractions. Thus the formula is finite local data plus those exact relations, at the stated large-grade threshold. It does not identify local congruence solutions with global points at smaller grades. It is a span formula: multiplicities of physical shell words are not recorded.

## 2. Deterministic preprocessing and module-only evaluation

Given the actual basis, all threshold and finite-table preprocessing can be made deterministic within the numerical costs of109. The Gram-cofactor nodes, kernel/HNF bases, modulo-eight reserved blocks and local searches use exact integer arithmetic and finite enumeration. The four equal-norm axes come from four fixed-dimensional rational-isotropy searches with the inherited explicit small-zero bounds: enumerate bounded boxes until a verified rational frame is found. Numerical frame norms and residue moduli are factored by trial division. CRT and measured norm upper bounds give a uniform completion threshold before any binary-large four-square problem is attempted.

The same applies to the full m-class constructor used for the finitely many retained residue classes. Its primitive normalization, short offset, reserved vectors, fixed-dimensional frame and measured uniform threshold are determined without a grade-specific four-square output. The source explicitly locates its randomized step only at the FINAL potentially binary-large four-square integer. Run the residue module transfer for ALL terminal states r mod R0, prepare the thresholds for its at most R0 K log_2 m retained classes, and take their maximum together with the cube thresholds. This computes G_d deterministically. No maximum over m^D addresses is taken. Separately acquired marked short bases may still have their own quantum or randomized cost; this corollary starts with the actual written basis.

Store each H_r by integer generators together with m Z^K. For a requested even g>=G_d, acquire C_(g,d) by the contraction equations. If Lambda_r is the full integer preimage of H_r under reduction modulo m, compute

    V_(g,d)=C_(g,d) intersect Lambda_(g mod R0)                    (2)

by ordinary integer kernels/intersection and HNF. Formula (1) proves that this is the actual value module. Its HNF rows need not be individual physical word values; they are genuine integer combinations of such values. No actual-value image is replaced by its saturation. Crucially, this evaluation need not generate any of the grade-g cube words or any of the grade-g full-residue lifts. Their existence and the containment m C subset V were already proved uniformly above the acquired threshold.

The deterministic preprocessing plus evaluation has the bound

    (2D d B0)^O(d^2) m_d^O(1) K^O(1) poly(beta,log(2+g)),          (3)

with a fixed exponent on original written height. The numerical modulus, basis bound and feature width remain fully charged. This improves the expected-time qualification for MODULE-ONLY output, not the bound on its numerical parameter dependence. If actual word generators are requested, the original grade-dependent lifting procedure and its expected four-square cost remain available and paid.

Written rational linear output maps and the existing exact trace-dual/intersection operation then give deterministic coefficient modules modulo identities at their written costs. These statements concern module and coefficient arithmetic. A supplied coefficient is not thereby a useful vanishing equation, and no passing norm or determinant gate is asserted.

## 3. A bounded reversible grade interface

Fix the actual lattice, d and the acquired preprocessing data. Bound the grade register to ell bits. Use a canonical padded encoding of the HNF basis, rank and any requested rational output-module data. The contraction matrix has entries of bit length polynomial in beta and ell; the residue preimages have entries bounded in terms of m and K. Integer-kernel and HNF bounds therefore give a uniform polynomial output-bit bound in K,D,d,beta,ell and log m. The deterministic runtime likewise has the bound (3) with log(2+g) replaced by O(ell+1).

Standard reversible integer arithmetic implements compute-copy-uncompute, giving a unitary map

    |g>|0>|0>  ->  |g>|enc(V_(g,d))>|0>                           (4)

on valid even grades g>=G_d in that register. Invalid grades return a specified invalid flag instead. This uses a fixed, bounded deterministic algorithm and its inverse, with ordinary reversible gates; a classically stored finite table can be compiled into a circuit at its full charged numerical size, so no unpriced QRAM assumption is needed. One may also recompute the finite residue data by the bounded algorithm. Reversible simulation and all padding/work bits have polynomial overhead in the already displayed arithmetic cost. The claim concerns a fixed written input lattice and acquired basis, not a coherent short-basis supplier for arbitrary lattice inputs.

There is no unknown sampling normalizer or tiny-success postselection in (4): it is a reversible classical FUNCTION evaluation. It does not prepare a uniform physical shell word, compute a theta coefficient, read a shell-count ratio, or preserve an unknown original minimum under a change of grade. No such operation follows merely from exact module evaluation.

## 4. Precise antecedents and unchanged scope

The direct [higher-degree theorem](HIGHER_DEGREE_HARMONIC_CUBES_AND_EXACT_LARGE_EVEN_SHELL_VALUE_MODULES.md) was reviewed in its frozen private precursor at SHA256 `4cd49b3a6b6b3d12ff5a22f16cd9f8585494c485d173ad3a4b7eba94027e53fd`, retained FULL including all saved-body and independent reviews. Its [exact finite-residue antecedent](EXACT_QUADRATIC_VALUE_MODULES_ON_SUFFICIENTLY_LARGE_EVEN_SHELLS.md), reviewed in its frozen private precursor at SHA256 `123bfc20467af7649b78f52217085f6903456babe3db0a2d9cda08efe69a0bb7`, supplies the actual-path residue transfer and all-terminal-state threshold construction, retained FULL. This corollary does not alter either proof.

The [base constructor](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md), pinned at the exact reviewed SHA256 `353bea28e88ebfd8d687ce6708ae8d8539633d6b8e9439d836175d29f6c941aa`, was freshly read in full for the deterministic-preprocessing claim; its opening and frame/final-step paragraphs distinguish bounded deterministic searches from the final randomized four squares explicitly. The [full-residue extension](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/LARGE_GRADE_WORDS_IN_ARBITRARY_AFFINE_CONGRUENCES.md), pinned at the exact reviewed SHA256 `5c62d64b72c4ca60d41c6c410b21428ca04419c6da7a251d9fa3f89e94305165`, is retained FULL and was freshly read for109. Their inherited primary isotropy, small-zero and four-square contracts retain the earlier exact review scope; no new primary-proof certification or numerical fixture is used here.

Reviewed private precursor: SHA256 `73ecea0248420b4b10d12fb4020edb2a488af2d633ec95d65716a880b3b9daba`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked publication copies may include their recorded metadata changes.
