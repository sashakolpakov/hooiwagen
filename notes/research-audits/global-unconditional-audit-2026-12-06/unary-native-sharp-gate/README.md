# Withdrawn before execution

The planned native coefficient reduction was stopped by a proved bound
for the entire intrinsic quadratic bank. No panel, freeze or run exists;
no candidate arithmetic, native call, producer or checker was executed.
All source files remain an unsealed design, not a tested implementation.

The original input is `perturbed_nonprincipal_degree32`, cap 8, in the
[saved acquisition case](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json).
Its verified `original_bound` records determinant **23725150497409**,
energy grid **1**, and determinant/grid lower bound **3**. The
[saved aggregate](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/results.json)
binds that case to SHA256
`ad5c81c92b80916d711dc3f06f8e1fb9c3983c78af2f9aa4cafbc9fd08c3d69b`.
The [independent PASS](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/independent_results.json)
binds the aggregate to
`40cb7721095daabd9ade7d93da9ba2d3726685a9f4ac8c324ce71e959d50b16d`
and retains the original interval **3–9**. These are inherited saved
certificates; no determinant, word search or old checker was rerun.

Write D=det(G)^(1/32). Because the saved energy grid is 1, the certified
determinant lower bound is ceil(D)=3, hence D≤3. The independently
reviewed [whole-bank theorem](../INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT.md)
gives, for every nonzero intrinsic quadratic direction with its complete
value normalization,

    ρ₂ ≥ (B/(2D))^(2m) ≥ (8/6)^16 = (4/3)^16 > 1,
    m=8.

Thus no change of coefficient basis, native reduction, or same-variable
power can produce a passing direction in this bank at cap 8. This is a
symbolic preflight refusal, not 32 newly evaluated row scores. It does
not determine the minimum or obstruct richer polynomial banks. The
degree-32 interval remains 3–9 and the global QP SVP target is unchanged.

The preserved [protocol](PROTOCOL.md) and [schema](SOURCE_SCHEMA.md)
describe one native Gram-input call, complete ideal images, exact
intrinsic sharp decisions with shared Sturm–Tarski chains, and original
quadratic readout. Root and the peer completed producer/wrapper static
reviews. Independent checker preparation and reciprocal review remained
incomplete when the experiment was withdrawn; [SOURCE_REVIEW.md](SOURCE_REVIEW.md)
records that distinction. The design remains applicable to eligible
inputs but was not retuned to another cap or input.

The planned 5/15/60/15/90-second stage limits and 195-second outer limit
were never exercised. There is no new numerical timing or result to
report. Source preparation/static-review time was not benchmarked. The
earlier acquisition's 35.210821750 seconds and fixed-power run's
13.054707291 seconds remain their separately recorded inherited costs.
All prior frozen sources and results are unchanged.
