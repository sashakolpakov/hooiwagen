# Frozen 12-dimensional height preprocessing check

Use three lanes of degree four, H=2²⁵⁶, and the physical integral squared norm
[
 H(|a|^2+langle a,bangle+|b|^2)+|a|^2+|b|^2+H^3|c|^2 .
]
In the concatenated power bases of the three lanes let S be the three-block negacyclic action. Hide by C=I+H² e₁₂ e₁ᵀ. Publish the two matrices G=CᵀG₀C, J=C⁻¹SC; the preprocessing function takes precisely those matrices. Before any score run, fix the fixture, code, dependence hashes and the following rules.

1. Use the repository's deterministic exact rational Gram LLL with δ=3/4, size reduction descending, half-up rounding, strict Lovász swaps and final exact GS checks. Write B for the first squared column energy. Retain all reduced columns with energy at most 2^(2N)B. Take all four marked rotations of retained columns, saturate their rational span inside Z^N by a unimodular row-HNF transformation, then LLL-reduce the saturated lattice again. Verify the induced integral marking, its order, and the isometry relation. Prediction is active rank eight.
2. Completely enumerate the closed original 3B ball in the ambient LLL basis and in the active basis, including zero and every sign. Use exact rational LDL and integer-square-root intervals with up to one million search nodes per ball. Verify the returned coordinates and energies in G. Independently enumerate all four physical coefficient pairs under the original 3B cap using H(a²+ab+b²)≥H(a²+b²)/2 and exclude the heavy lane by H³>3B. Compare all three sets in public coordinates. Save shell counts, enumeration nodes, a deterministic hash of the full equal set, and a largest-coordinate original minimizer.
3. In the actual active re-LLL basis form the integer matrix with entries nearest to 32 G_active/B, tie-to-positive-infinity. Enumerate its shortest shell exactly via the minimum diagonal incumbent. Compare every signed returned word against the original energy and shell. The frozen failure prediction is 24 vs 16. Keep any disagreement. This is a negative control for ordinary rounding, not an implementation of Frank–Tardos. The conjectured external compression theorem is not being benchmarked here.

Run one input with a 60-second wall limit for the entire check. Record exact arithmetic work and local elapsed times; no input filtering or alternate reductions. An enumeration exception or deadline is a failed or censored check. Keep it visible. No explicit hand-designed compressed Gram and no quantum solver are part of this replay.
