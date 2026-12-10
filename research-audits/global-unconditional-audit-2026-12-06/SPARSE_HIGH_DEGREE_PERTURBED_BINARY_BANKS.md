# Sparse high-degree binary banks with a small coefficient-module rank

Analytical corollary, 10 December 2026. This separates numerical tensor degree from coefficient-module rank in the perturbed-semilinear interface. It is a cost and complete-readout statement, not a universally passing equation theorem.

Use the original unary source, exact reading fiber C_a and map A of [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md), SHA256 `d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a`. Thus sigma fixes Q(i), A(x)=gamma sigma(x)+sum u_i ell_i(x), and on C_a its perturbation is the known constant b_a. Sources of ordinary rank at most two are solved directly. Assume henceforth that the source rank is greater than two.

Fix a numerical degree h>=1 and a written nonempty set S contained in {0,...,h}, with p=|S|. Use only

    f_j(x)=x^(h-j)(Ax)^j, j in S.

The downward closure needed for two-additive-reading acquisition is the union of the rectangles

    D_S = union_(j in S) { (u,v): 0<=u<=h-j, 0<=v<=j }.

Its size is at most min((h+1)(h+2)/2, sum_(j in S)(h-j+1)(j+1)). In particular S={0,h} has exactly 2h+1 predecessors. The deterministic translation/Newton theorem acquires the ACTUAL ordinary value module on C_a at polynomial cost in n, h, |D_S| and written height. Project to S, take its R-span and acquire its complete R-valued dual Gamma_S. This is the actual projection of value vectors followed by duality, not an arbitrary saturation or the projection of the full coefficient lattice.

Gamma_S is a full projective R-lattice of rank p. Indeed a nonzero relation in the selected columns is a nonzero homogeneous binary polynomial. The parent proof shows that its zero set on the source is covered by at most h affine Q(i)-lines, which cannot cover a full affine lattice of rank greater than two. Consequently the value span has K-dimension p. No global identity is silently retained as a small coefficient.

Every nonzero acquired polynomial has the same complete reader as the parent: factor P(T)=sum_(j in S)c_j T^j over K, retain every K-root, solve (gamma sigma-M_lambda)x=-b_a, and intersect with the original fiber. There are at most h affine ordinary-rank-two problems. A zero root, a nonzero constant polynomial, repeated roots, empty sections and the forbidden original word zero are all dealt with exactly as in that proof. Numerical h, root heights and every failed branch are charged. There is no useful-root sampling step.

For a declared reference, the mean Gram requires p^2 column pairings. Each output embedding still involves only the four real forms given by x and Ax. The moment formulas and geometry qualifications of the parent therefore remain valid with degree h and coefficient dimension np. Multiplication of the field output by zeta preserves the pointwise q0 norm. For an acquired rational reference Gram this gives an invariant marked coefficient lattice; for a rational upper Gram use the already priced output-mark average. This requires no diagonal action of the input mark on the selected columns and no source scalar-weight decomposition.

Consequently a small-rank primary selector is called at rank p, NOT at rank h+1. In particular the endpoint bank has rank two at every numerical h. For fixed p its canonical-filtration cost is exp(O(log^2 n)) times a fixed polynomial in the written coefficient input. The arithmetic, moments, root finding and bit heights still depend polynomially on numerical h and the displayed closure size (and on the previously stated sector-parameter factor if that reference is used). Quasipolynomial numerical h and a quasipolynomial portfolio therefore give general quasipolynomial total cost with a fixed original-bit exponent. For polylogarithmic p use the actual primary rank dependence; it is general quasipolynomial, not automatically a uniform log-squared exponent.

A separately proved strict evaluation/filtration gate, or an exact useful reference identity, can therefore be composed with this complete reader without a large-bank-rank penalty. This observation does not prove that the gate passes. The endpoint bank in particular only offers equations c_0 x^h+c_h(Ax)^h=0, so its roots need not include the ratio of any minimum. Nor does the endpoint bank contain a general known linear equation raised to the h-th power: that expansion ordinarily uses all h+1 columns. Replacing the two readings by a known useful linear combination would require acquiring that combination, which is precisely not supplied here. Increasing h or changing a redundant presentation is not asserted to create arithmetic gain.

The inherited calibrated tower control (unpublished contextual manuscript, reviewed SHA256 `ca40b10a4ee10622ea3dbb73cd1a57b519436c5f5318d2251429281b5f7916ba`; not an operative dependency here) gives a different check: its passing powered single column is explicitly known on a previously proved minimum-containing cap. It validates composition on that already solved family; it is not an uncalibrated passing instance of the endpoint bank. The next substantive requirement remains an input-derived minimum-bearing reference and a passing relation in a bank whose entire acquisition, selector and reader have these costs.

Provenance: the reviewed private precursor has SHA256 `14eca9b96a5cdcda064cd8de7faeb3e212d523662a8288cd4f0e4f06f6b636f6`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
