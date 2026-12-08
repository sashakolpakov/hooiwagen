# Frozen rule for lifting first-shell directions after modulus thinning

Use the existing deterministic graph compiler in DYADIC_GRAPH_LIFT, including its parity rounding and smallest allowed dyadic Q. All inputs already have the coefficient metric and check map U. The source index and witness must pass the compiler's own exact verification. Each of three sources has two independent runs, at child moduli 2 and 4. Each run has a 60-second subprocess deadline including setup, selection and validation. Keep every timeout and error.

| Source | Degree and ring rank | Check and squared cutoff B |
|---|---|---|
| Split prime at 2 modulo 17 | 4, 1 | Integral words vanishing at 2. Use the replay's B=5 and witness 2−X. |
| Split prime at 94 modulo 193 | 32, 1 | Integral words vanishing at 94. Use B=3 and witness 1−X³+X¹³. The source is P itself. If P were principal, P/bar(P) would be principal, contradicting the order-17 certificate. [Class certificate](../../../../SHORT_GALOIS_CLASS_RELATIONS.md#bounded-powers-and-an-order-17-example) |
| Two Gaussian checks of index 45 | 2, 2 | The exact rows from the original compiler replay. Use B=7 and witness (−1,−1,1,2). |

For q equal to 2 or 4, form the child graph by reducing the parent's H modulo q. For a child coefficient vector r in its x track the other residue is Hr. Compute its minimum ambient squared energy by independent coordinate centering on both tracks. Account for every tie at q/2. The first shell is strictly below q² since H is the identity modulo 2 and the residue x=(q/2)e_i gives a word of norm q²/2. Enumerate every possible nonzero first-shell residue through this upper bound. Since x and e have matching parities, the centered x energy plus the Hamming weight of its parity is a lower bound. Price all residues satisfying this necessary condition, including those above the eventual minimum. Store the entire signed shell count and the number of distinct x residues on it.

For each first-shell x residue retain all its integer multiples modulo q, including zero. The entire first shell already contains every signed scalar rotation. Verify the final union is stable under the blockwise rotation. An individual ray allows only an integer multiple and a signed scalar rotation. Sums of different rays belong to a separate comparison. Taking arbitrary ring multiples would already span the full graph modulo 2 on a rank-one input.

For each retained residue enumerate every integral x in that residue's affine fibre through q₀(x)≤B. The compiler guarantees this source-coordinate bound for every parent word below its half-integer threshold T. Use bounds on coordinate ranges and on remaining squared length. Compute centered e=Hx mod Q and test the full parent energy. Verify Q>2√T in the individual case, which certifies that only this e can be affordable. Record every empty fibre, rejected word, zero, enumeration prefix, pruned edge and affordable survivor.

An independent, unthinned traversal enumerates the entire source-coordinate ball through B. Verify integrality of Ux against the exact parent-energy test for all points and check actual completions against (aI+E)x on every accepted word. Record reference work and the complete parent shell. Only after selection, compare all returned words with the true shell and compute the minimum child residue energy of each true minimizer. At q=2, record its exact number of first-shell residues needed in an additive expression, namely the Hamming weight of x mod 2.

All cases, thresholds and work limits are fixed before candidate outcomes. These tests concern a particular finite residue selector on actual compiler outputs. They measure no quantum execution or unrestricted complexity bound.
