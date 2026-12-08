# A global threshold theorem and a failed row-discovery attempt

The unrestricted quasipolynomial goal remains open. This round produced an
unconditional certificate-degree bound for all homogeneous integer graphs,
but the bound depends on numerical energy. The tested row-discovery extension
did not solve the difficult examples. Neither is reported as completion.

## Socratic proof: which part of the arithmetic requires high degree?

**Root:** Can bounded energy force enough physical sparsity to bound exact
Boolean certificate degree, without assuming projected witnesses exist?

**Peer:** Yes. Every active magnitude bit costs at least one unit of energy.
An energy-cap localizer kills supports larger than B. Descend over smaller
supports and their signs. Higher-support zero moments erase every unspecified
physical digit, so the surviving physical word becomes fixed in the necessary
localized equations.

**Root:** Does checking a violated congruence then require conditioning all
quotient bits, reintroducing a coefficient-height cost?

**Peer and root, independently:** No. A positional binary variable fixed to a
noninteger scalar is refutable at degree two. Its top bit is forced by the
fact that its weight exceeds the sum of all lower weights. Forced-bit moments
collapse globally at the same degree; the argument does not accumulate a
conditioning prefix. Branching on the quotient sign costs only a constant.

**Proof auditor:** The zero-extension bookkeeping remains valid even for
unselected physical sign bits and quotient localizers. The conservative bound
is **2B+4**, independent of coefficient heights and quotient bit count.

The [theorem](SPARSE_ENERGY_SA_BOUND.md) covers arbitrary rectangular integer
graphs and positive row moduli, with exact signed-magnitude encoding. It needs
no cyclotomic or fixed-rank promise. The [independent proof audit](SA_NUMERICAL_THRESHOLD_AUDIT.md)
checks every support-descent and degree step. Exact rational LP can therefore
find a refutation in `M^{O(B)}` time for M Boolean variables. This has the same
general scale as sparse-ball enumeration; it is not a new general speedup.

The distinction from the requested result is essential: a polynomial number
of bits for B permits an exponentially large numerical B. The existing height
compression does not make B polylogarithmic. The remaining problem is to handle
simultaneous physical digit choices without paying for them individually.

The root also implemented the [scalar certificate constructor](binary-scalar-sa/README.md).
It emits explicit rational polynomial identities, not merely numerical solver
statuses. All 98 fixed controls passed, including 64-bit magnitudes. The
proof auditor independently verified all 40 stored certificates and the
polynomial coefficient-bit bound. This validates a constructive component of
the proof, not unrestricted SVP.

## Socratic implementation challenge: price more joint rows

**Root:** Can exact projected prices and one global PSD inequality certify a
previously unresolved dense graph without enumerating its physical ball?

**Implementation auditor:** A frozen LLL-based discovery schedule supplied
92 primitive rows in the degree-eight, modulus-16 case. Exact rational PSD
verification gives lower bound about 13.8903, while the incumbent is 27.
More decisively, the entire discovered portfolio has trace-only ceiling
`5120/317`, below 26. No PSD reweighting of these rows can certify that incumbent.

**Root:** Does allowing previously rejected nonprimitive rows bypass that
ceiling? Their projected images need not be purely dyadic ideals.

**Implementation auditor:** We retained all 185 discovered rows, computed
their 35 distinct image ideals, and gave each image a readily checked upper
bound on its minimum. Even these optimistic prices give ceiling `5120/301`,
still below 26. Exact image-SVP pricing could only lower it, so no such calls
were justified.

The [experiment and independent checks](joint-row-search/README.md) preserve
all unsuccessful cases, generated rows, rational certificates and ceilings.
They exclude only the specified finite portfolios. The separate
[joint-row and covariance audit](JOINT_ROW_AND_COVARIANCE_AUDIT.md) checks the
broader shallow-cell ceiling and supplies a polynomial exact LP for the
diagonally-dominant subset of fixed-row weight certificates.

The covariance examples have local factors at every prime but no global
lattice-word factor. Those factors do not automatically give positive,
compatible moments on real Boolean digits. Consequently they neither prove
nor refute the missing polylogarithmic bound for the exact arithmetic encoding.
The original goal stays active; no conditional theorem is counted as achieved.
