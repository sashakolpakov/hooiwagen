# A proved power closes the degree-eight unary input

The single frozen run and independent checker passed, certifying
**exact minimum 7** for `unresolved_unary_degree8`. The original word
`(1,0,0,0,0,0,0,0)` has energy 7. New outer-wrapper time was
**1.203259333 s**, including producer and independent checker. There
was no new LLL, coefficient search, original-lattice enumeration or
child-tree search.

The preceding [quadratic acquisition](../unary-trace-square-acquisition/README.md)
and [powers 2, 4, 8](../unary-trace-square-powers/README.md) remain frozen
with UNKNOWN interval 6–7. The
[sharp-margin theorem](../QUADRATIC_POWER_DIRECTION_AUDIT.md) then proved
that predetermined power **256** of saved row 2 must pass. No extra
power was probed before this run. This is a distinct certificate
continuation, not a revision of the earlier outcomes.

## Exact certificate and original children

The acquired row is `f=(1+w+w²)xy`, with full value-ideal norm 1.
Its same-variable power used 255 exact recurrence updates. Its exact
score is the rational `result.score` in the immutable
[kernel record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/kernel.json): approximately **0.00584575579916479**,
strictly below the proved **85/99 < 1**. The saved numerator and
denominator have 5,929 and 5,937 bits. The complete exact fraction,
T₂₅₆, κ, δ and normalization factors are retained there; floating-point
values do not enter acceptance.

The strict integer-valued norm test forces f=0 for every original word
through energy 6. Both axes were freshly intersected with the original
lattice using unrestricted rational parameters. The saturated bases
select its even and odd coordinates, respectively; both acquired Grams
are

```text
 7  1  0 -1
 1  7  1  0
 0  1  7  1
-1  0  1  7
```

Original action J carries the first child basis to the second with
identity coefficient map. Both child minima are 7: determinant 2,209
gives unary integer lower bound 7; independently, all row radii are 2,
so the integer-support Gershgorin bound is `min(7,2·5)=7`. A basis word
attains 7 in each child. Thus the full cover excludes every original
word through 6, proving the minimum with the original energy-7 witness.
All saturation certificates, actions, Grams and words are in the
[producer record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/producer.json) and [bound result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/results.json).

## Independent route and controls

The checker contracts the 257 monomials of
`b^256 v^256(u−t v)^256` in a diagonal Hermitian metric, without replaying
the invariant recurrence. It verifies the exact final field value,
norm and ideal exponent, both original children and their J-isometry.
The [independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/independent_results.json) is PASS.

All three fixed controls passed:

- Gaussian `2x²`, ideal (2), power 256: exact score 1 is rejected by
  the strict test.
- Gaussian `2xy`, the same ideal/power: exact score
  `1/binom(512,256)` matches the closed contraction.
- `[2I₄;0]` acquires parameter lattice `(1/2)Z⁴` and its full saturated
  integer intersection.

All three corruptions were rejected: altered final power, wrong
nonunit ideal exponent, and omitted axis. No failure, partial result,
timeout or retry occurred. Optional child LLL/tree and process-failure
branches were not exercised.

## Work and cost accounting

The main tracked core recorded 255 recurrence updates, 544 field
multiplications, eight field-inverse calls including nested calls,
one real-field norm and two explicit rational-power calls. Its rational
primitive ledger records 5,563 additions, 4,456 subtractions, 10,779
multiplications, 264 divisions and 43 negations. The two scalar controls
add 510 recurrence updates. These count explicit calls, not Fraction
internals or native HNF/library operations.

The main core's largest observed rational operand/result was 10,880
bits; its final output maximum was 5,939 bits. The checker observed
5,939 bits at its recorded contraction positions. These scopes differ
and are not peak-memory measurements. Before corruption replays, the
checker counted 514 xy monomial terms, one pure term, 1,024 binomial
updates, 512 ratio updates and two saturated children. Including
corruptions, the term counts were 771 and two, with 1,536 binomial
and 768 ratio updates. Producer transcript hashes and counter/progress
shapes are bound as instrumentation; mathematical truth comes from
the independent final-value contraction.

There are 14 compact checkpoints and one final main kernel record.
The complete intermediate tensor space is never materialized.

| Measurement | Seconds |
|---|---:|
| Constructor/source-copy work | 0.003294250 |
| Constructor, hashing and prepublication envelope | 0.014848250 |
| New outer wrapper | 1.203259333 |
| Inner panel | 1.072769541 |
| Producer process | 0.770228417 |
| Producer envelope | 0.772649041 |
| Main power core | 0.261234500 |
| Main validation/power/readout | 0.292494208 |
| Controls internal work | 0.089030083 |
| Independent checker process | 0.294356583 |
| Independent checker internal work | 0.119149625 |

These are nested measurements; do not add them to the outer time again.
Prepublication excludes interpreter startup and final seal publication.
The earlier 35.210821750-second acquisition and 13.054707291-second
power continuation remain separately charged, with their constructor
and source envelopes in [panel.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/panel.json). This is not a cold
replay or generic unary runtime claim.

## Provenance and limits

The seal binds 77 files, including both theorem notes and inherited
certificate dependencies. Initial/final inventories contain 21/28
entries and 159,085/165,479 bytes. Open outer logs and future outer
records are excluded there and bound separately by the
[outer record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/outer_process.json) and [completion](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/completion.json).

- [Seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/freeze.json): `ed0bb4ff5fc19b74caef390bb16045c38a2fe0b504431062842e56411a76344e`.
- [Kernel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/kernel.json): `de8c8af55be9d2ddf4531753d9c0b669fb79d30d920929fb1787349c5e00913b`.
- [Results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/results.json): `b018ff98fb85f96343ae66576880ed9f5c378a17536fbdafe5496eb90d5af09b`.
- [Independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/independent_results.json): `e47d7ce8fefb38b77667008bfe2486e7b25d87725654cc94a21c45497236e2de`.

The frozen [protocol](PROTOCOL.md) retains its initial proposal-stage
opening. The later [source-review record](SOURCE_REVIEW.md) records
the completed independent reviews and root's explicit once-only run
authorization. No frozen source or theorem was edited after sealing.
The completed [read-only postreview](INDEPENDENT_REVIEW.md) checks all
sealed hashes, inventories, process/log bindings and reporting without
replaying producer, checker or mathematical arithmetic. It records a
corrected metadata-only log-helper assumption; no frozen artifact changed.

The success uses a proved positive sharp margin for this acquired row.
It gives neither a uniform power bound nor guaranteed coefficient
capture on arbitrary unary inputs. The degree-32 control remains
UNKNOWN 3–9; the unrestricted QP quantum SVP goal remains open.
