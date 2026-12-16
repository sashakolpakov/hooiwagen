# Two exact rank-256 shells above the public word ideal

Let \(x\) be Niharika Gauraha's word of squared length 601,161,490 on the official rank-256, conductor-512 seed-zero input. Adjoining 23,525,401,537,537 cosets of \(xR\) gives a full-rank subideal with exactly 512 shortest vectors, the signed rotations of \(x\). Adjoining the complete dyadic subgroup enlarges the index over \(xR\) to **188,203,212,300,296**. The whole first shell remains the same. The larger subideal has 1,035-bit index in the organizer ideal.

For each word through the target radius, the cyclic average of the projected quadratic form gives a signed rotation passing one 48-coordinate test. The expanded projected search gives 120 nonzero rotation orbits of fractional residues. Ten filters exclude 116 of them. Exact affine searches in all 256 coordinates settle the other four. The integral residue gives the signed rotations of the public word. The two readers check original membership, the spectral comparison, exact indices and closed search endpoints. [Build and replay](README.txt) · [Integer mixed search](dyadic/verify_mixed.py)

A second checker excludes 1,536 specified translates of this enlargement through squared length 300,000,000. [Translated word and quotient checks](../rank256-affine-gate/README.md)
