# Independent post-run review

Read-only postreview: **PASS**. No producer, checker, field operation,
LLL, root routine, or search was rerun. The frozen sources and outputs
were preserved.

I recomputed all 23 frozen file hashes, including inherited source
bindings, and every entry of both saved inventories: 61 files and
23,478,398 bytes initially, then 68 files and 23,490,427 bytes finally.
All sizes and hashes match. The panel, aggregate, independent result,
panel process and outer completion bindings also match. Saved process
objects agree with their separate records; all process exits were zero,
without a hard timeout or launch error. Closed log hashes match. No
orphan temporary files were found.

Both original-input bindings and all 48 immutable checkpoint bindings
agree with the saved panel. The records retain the intended conclusions:

| Case | Rows tested | LLL status | Outcome |
|---|---:|---|---|
| Degree 8 |8|Complete|UNKNOWN, lower 6 and upper 7|
| Perturbed degree 32 |32|Soft limit, valid partial basis|UNKNOWN, lower 3 and upper 9|

All forty recorded scores exceed one; none is marked accepted, and
neither case has a passing row or a child. The degree-32 soft stop is
explicit, not presented as completed reduction. These records do not
exclude other mixtures in either full coefficient bank.

The saved independent PASS reports 564 source evaluations, 8,592
independent cross generators, all 510 LLL events, forty candidate rows,
four controls, the complete 81-word control box, and three rejected
corruptions. The final records contain 96 and 414 LLL events respectively,
and 12 and 36 checkpoints. The main root/readout, paired-child and child
search branches were not exercised. The ordinary control separately
tested the search path, with eight nodes and minimum two. These are
the results of the already completed independent run, not a second
mathematical replay by this postreview.

The README's timing scopes and artifact counts agree with the records.
The outer interval was 35.210821750 seconds, including the nested panel
interval of 35.056807292 seconds. Producer envelopes total 15.938037917
seconds; independent checking used 18.891793083 seconds internally and
19.092740834 seconds including its process. Construction and pre-seal
publication preparation took a separate 0.100704041 seconds. These
nested intervals must not be added together. The two inherited source
process costs remain separately identified.

| Artifact | SHA-256 |
|---|---|
| Panel |`b307eba949b600d46223fa46c7cc8534d5580e531928cf93b148bdb4ae4f989b`|
| Freeze |`e502fdefb276c043ce5e06d144d984cf77e50d454caa0b1dc8c5f32a2ea77f31`|
| Producer aggregate |`40cb7721095daabd9ade7d93da9ba2d3726685a9f4ac8c324ce71e959d50b16d`|
| Independent result |`b69f4190d51797b457cd3525af1192a83cc138a60b389cfd42c20af3cc18372f`|
| Outer record |`87b7338843bd6cad7a9d73814e0e2abd8462fb0f1e9b039926b8c980d448e529`|

The experiment validates the arithmetic acquisition and the stated
declines. It supplies no new exact unary minimum, uniform capture
theorem, or unrestricted quasipolynomial SVP algorithm.
