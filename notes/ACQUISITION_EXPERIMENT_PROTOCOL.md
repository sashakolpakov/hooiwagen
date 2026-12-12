# Frozen lower-field acquisition experiment

The experiment tests a concrete input-generated collection of lower-field subproblems. The selector receives only the Gram matrix and cyclotomic action. The independent parent minimum and its vectors are evaluation data.

The exact rule and budgets are in [the frozen JSON protocol](../code/experiments/lower_field_acquisition_protocol.json). Source and dependency hashes are recorded before the fresh cases run. Corrections must be documented. Outcomes cannot change the mathematical menu or corpus.

## Fixed rule

Use exact deterministic Gram-LLL with parameter \(3/4\), the repository's descending size reductions and half-up tie handling. Choose eight reduced basis columns by energy, breaking ties by column index.

Let \(m\le4\) be the largest dyadic degree with \(2m\le n/2\). In degree 32, \(m=4\) and the lower field acts by \(S=J^8\). Generate each anchor's \(S\)-span, then every pair's span after shifting the second anchor by \(J^t\), \(0\le t<n/m\). Use all pairs \(i\le j\). Saturate in the original integer lattice, deduplicate exactly, and solve every distinct child of dimension at most eight under the original restricted metric.

The search cap comes from each child's own reduced basis. Charge 200,000 enumeration nodes per child and 10,000,000 per case. Exhausted searches remain censored. Process the entire menu regardless of the incumbent. Report anchors, singletons and pairs separately. Signed cyclotomic rotations of a verified output are also valid and enter the coverage statistics.

## Fixed corpus

Use the degree-32 nonprincipal order-17 lattice at its canonical metric and the exact metric where the earlier binary-unit sampler had zero success. Add eight fresh cases consisting of free/nonprincipal pairs at seeds \(0,1,2,3\).

The independent generator uses SHA-256 labels beginning with dyadic-lower-field-holdout-v1 to generate two dense polynomials with coefficients in \(\{-1,0,1\}\). Apply the invariant metric
\[
G'=G+f_1(J)^{\mathsf T}Gf_1(J)+f_2(J)^{\mathsf T}Gf_2(J).
\]
All seeds are retained. Exact generation details are in [the corpus source](../code/experiments/acquisition_corpus.py). The historical controls have previously certified minima three and nineteen. Fresh parent minima are withheld until source hashes are frozen.

## Independent evaluation

A separate PARI/GP search supplies an integral witness upper bound and verifies a unimodular reduction. Exact rational LDL enumeration certifies the complete parent minimum shell, with 5,000,000 certification nodes and 150 seconds per case. Proposal work is included in total elapsed time. Its internal nodes are unavailable. Reference exhaustion leaves the exact optimum unknown.

For each stage measure the best energy, the fraction of the independently certified shortest shell recovered, and signed-rotation orbit coverage. Record candidate construction, duplicates, unsuccessful children, exhaustion, enumeration nodes and wall time. Canonical-metric energies determine whether fresh minima leave the old canonical shell.

A parent minimum in a saturated sublattice is necessarily a minimum of that sublattice. Higher-shell diagnostics therefore use the two projected component lattices of an independent pair, with the original metric restricted to each. Those projections may be oblique. Record their exact minima and the chosen vector's component energies. Count smaller distinct energy levels when the separate diagnostic budget permits it. The combined vector must satisfy original membership and energy.

A completed case with selected energy above the certified parent minimum disproves coverage by this fixed menu. A budget exhaustion is censored work. Finite success leaves uniform coverage as a further proof obligation.
