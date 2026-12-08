# Independent source and artifact review

The corrected frozen composition passes. This review read both programs,
the stored geometries and summaries, and recomputed frozen file hashes.
It did not rerun either composition attempt or either archived minimum
search. All 23 hashes in the first freeze and all 29 in the second match.

The original attempt failed before acquiring the base: the archived
`source_sha256` is a filename-to-hash mapping, but the first assertion
compared it to one digest string. The preserved failure took 0.342940
seconds. The corrected source changes that comparison to the full frozen
mapping and uses a separate output directory; there is no geometric or
mathematical change. The corrected attempt passed in 0.290986 seconds.
The sum of recorded attempt times is 0.633925 seconds. Historical source,
results, first-failure files, and both protocols remain unchanged.

The ideal-membership binding is sound. At the distinguished split site
the numerator has valuation at least two; at every other site except
the conjugate inverse it has valuation at least one. These independent
conditions have index `p^2*p^(n-2)=p^n`. The numerator basis has that
same determinant, so containment gives equality with `p*(P/bar P)`.
The basis is also bound to the original degree/prime/root metadata and
its archived hash. The saved norm-three witness is integral in this basis.

For the graph, the upper cross block `16*h^T*G` and its transpose agree
with the physical embedding `(x,z) -> (Bx,(I+4J0^16)Bx+16Bz)`.
Its invertibility and exact Gram identity certify positivity. The code
checks integral input/action/transport/witness coordinates, the complete
conductor action, both first-track membership and graph-residual membership,
and energy 54 in the written Gram and physical embedding. The dense
unimodular transport preserves those identities. Both complete 64-dimensional
records and the three rejected corruption controls are saved.

The lower bound uses the separately proved minimum-value multiplicativity
and the archived minima 3 and 18. It is certificate composition with explicit
dependencies; it does not discover a hidden factor or independently reprove
the base theta calculation. One simple shortest witness suffices; the theorem
does not require all minimal tensors to be decomposable. No assertion about
the Steinitz class of the direct square is inferred from the nonprincipal base.

Reviewed by `/root/proof_audit`, with no benchmark rerun.
