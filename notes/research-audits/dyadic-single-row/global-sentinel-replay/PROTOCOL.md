# Frozen sentinel check in degree two

Use R = Z[i], Q = 4, H = 1+2i, coefficient norm, and no additional fixtures. The source minimum is predicted to be four. Use squared cutoffs B = 3, 4, 5 in that order. With S = 2B+1, the augmented source energy in coordinates z = (y,x,k) is S‖y‖² + 2(‖x‖² + ‖Hx+4k‖²). Expected winning bits are one, zero, zero. The counted law excludes zero.

Construct three-track rounded physical graphs with grid denominator 2^20. Let C = I + E31 + E32. Split C⁻¹A into ten alternating triangular factors, starting with the upper identity, then the lower factor C⁻¹(I+H E32). For a determinant-one diagonal pair use U(t−1)L(1)U(1/t−1)L(−t), first on lanes 1 and 2 at t = σ√S, then lanes 2 and 3 at t = σ²√(2S). Use a 90-decimal-digit proposal for rounding. Round each coefficient into its prescribed parity, with nearest-even quotient on ties. Verify the resulting integers by rational inequalities on the output.

Check each cleared factor modulo 2R, the output determinant, the graph congruence on all generators after Newton inversion of the top pivot, and commutation with i on all lanes. Test all 64 free parameter residues modulo 2R, including 1+i. Compare both first-lane coefficients to the input sentinel.

Enclose σ² = (64S)^(−1/3) between consecutive 80-bit dyadics by integer cube comparison. Prove both Loewner inequalities for the compiled Gram by exact rational leading principal minors, with relative norm tolerance 1/[100(S+2)]. Enumerate every word through source grade S+2 by a six-coordinate physical coefficient box, testing source graph membership. Charge all rejected candidates. Record physical minima for both bits and shell counts, and use the global lower Gram bound to exclude all omitted words from these minima. Certify the infinite Gaussian tail estimate by rational inequalities without numerically summing exponentials.

Run the three cases once with an external 30-second wall limit for the full run. Keep all failures. This is a classical check of the reduction on a specified source.
