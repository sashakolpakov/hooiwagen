# Proper-field pair projections: frozen arithmetic checks

Alexander Kolpakov

Freeze this protocol before running the script. These are constructed controls, not random inputs or a distributional success test. Two earlier exploratory slopes at modulus sixteen motivated the discussion but are not used here.

Use degrees n=2,4,8 and source ideals 2^k R with k=2 and k=n+1. Compile with the prescribed folded residue S=1-X modulo two using the exact rounding inequalities in FIXED_BINARY_LAYER_UNIVERSALITY.md. Use membership multiplier 2^-k, incumbent B=4^k, rounding operator bound C=2n, the least power-of-two a at least 16C(B+2), and the least power-of-two Q divisible by 2^(k+1) and exceeding D(1+a+C)(1+a)(B+1), where D=2^(kn). Round each coefficient of QU to the prescribed pre-fold residue modulo four, breaking equal-distance ties toward the smaller integer.

Check all separation and grade inequalities exactly. Invert 1+K modulo Q/2 by the adjugate of its integer multiplication matrix, and form the actual folded graph. Transport the complete source shell, certify its common energy and membership, and verify that every transported coefficient is divisible by 2^(k-1). Completeness is certified by the compiler's inequalities, not by an independent large-dimensional shortest-vector oracle.

For each odd Galois exponent, every proper standard degree d dividing n, and every ordered choice of one input and one output coefficient block, form the projected integral graph basis. Compute its column HNF and require the identity of size 2d. Enumerate its 4d signed unit first-shell seeds and count how many projections of certified parent minima lie in that shell. Report all view counts, failed seed counts, arithmetic checks and any failures. Count repeated views explicitly; do not advertise them as distinct subproblems.

The expected theoretical claims are full projected coefficient lattices and zero retained minima. An unexpected result must be reported, not removed or repaired by changing the panel. No Gaussian or quantum sampling is involved. Save exact parameters and counters to results.json with hashes of this protocol and the checker.
