# Independent post-run review

The single frozen algebra control passed all eight cases. Independent
evaluation of all 187 domain points agreed with the producer's full
value spaces and annihilators, both for every coordinate-zero stratum
and for their combined span. The final ranks, in frozen panel order,
are **2, 3, 3, 3, 6, 8, 8, 13**.

The checker imports no producer arithmetic. It represents extension
field elements by coefficient tuples, verifies the tiny defining
polynomials are irreducible, reconstructs the written local polynomial
bank, and computes every relative norm as the determinant of its
multiplication matrix over the base field. The producer instead uses
coefficient Frobenius, cyclic carries, mask-separated matrix-tuple spans,
and exact coefficient descent. The agreement is between whole spaces,
not only their dimensions. The eligible large-base-field tensor-row
cross-check also agrees.

The control exercises positive-exponent reduction to canonical exponent
zero, the all-maximal-digit exclusion, origin and coordinate-zero strata,
duplicate/zero columns, and finite-field cancellations. The saved
carry-one paths for the monomial X^(Q-1) and the zero-supported function
1-Norm(X^(Q-1)) were independently checked. In base field F_2 the
Norm(X)^2=Norm(X) identities also passed. All three targeted corruptions
were rejected: changing a known constant-column coefficient in a true
relation, omitting the origin in the first case, and changing the
multiplication-table value of one times one.

The wrapper took 0.395462833 seconds, including producer and checker
process startup. Producer internal time was 0.062538458 seconds; checker
internal time was 0.076625042 seconds. Their process times were
0.199320833 and 0.193605291 seconds. Sealing took a separately recorded
0.013763917 seconds. No retry, timeout, or incomplete branch occurred.
Tuple/mask offer identities and field-table construction counts were
independently verified; other field-operation counts remain explicitly
labeled producer instrumentation.

Read-only postreview recomputed all nine frozen source/input hashes,
all eight case bindings and all completion-inventory hashes. It did not
rerun either program or enumerate the fields again. The result hash is
`c3207e878717094f99face5ad53e7871c8b8cde666802b560e74010aefcddde8`;
the manifest hash is
`d51264cc7dc5731fe61b61ab7ce1b775c0d407eef9fee2ccb1b4c9be45722515`.

The deliberately tiny field tables and exhaustive checker belong only
to this finite control. The general operation is the exact span theorem
proved in the accompanying notes, not an extrapolation of these timings.
This run does not implement prime-power lifting, complete Int(V)
saturation, or the unrestricted quasipolynomial SVP algorithm.
