# Independent source and attaining-state review

The separately sealed single scan passes and improves the derived interval
to **30 <= minimum <= 45**. It does not exclude the threshold 44 or establish
the minimum. The old Bellman run remains UNKNOWN.

Before execution, the reviewer checked the sparse-state inequality, the
signed differences, exact eligible set, complete histogram, first-minimizer
rule, endianness, transitive array bindings, exclusive publication and the
20-second external process deadline. The scan makes no transfer update.

After execution, the reviewer recomputed all eight source/input hashes and
the result's original-result, original-verifier and new-freeze bindings.
Only four direct array reads were used for the numerical spot check: at
index 164262 the values h0,...,h4 are 0,30,57,85,115, whose successive
differences are 30,27,28,30. The state decodes to residue 8645, digits
[5,0,7,0,2,0], and previous coefficient -2. These agree exactly with the saved
attaining record. No second full scan, old checker, optimizer or Bellman pass
was run.

The one producer scan visited 4,980,736 indices and 1,333,742 eligible states,
reading 8,981,962 potential values. Its histogram records ten states with
joint maximum 30. The histogram total and minimum were checked against the
saved summary; the minimum-over-all-states assertion relies on the audited
single scan, not on pretending that the four-value spot check proves global
minimality independently.

The new process took 1.175682375 seconds including startup; its internal
1.122073750 seconds is contained in that figure. Source sealing and the
inherited Bellman run are separately recorded. The result SHA256 is
`d963b318d27fa952fe0167951c0fb660820157aae2d6adc01d3eee2d35ee5786`.
The new freeze SHA256 is
`9d01896b9bf0f8fb632687ded56574d1e46d2b93d8183a5da5d1137d7162c22b`.

The lower bound is sound because a genuine closed through-44 word satisfies
all four differences at the same anchored state. Larger-energy words and
the x=0 branch also satisfy the bound. No unrestricted complexity or global
SVP conclusion is inferred from this finite calculation.
