# Eight original cases: composed exact-certificate portfolio

All eight inputs in the original
[arithmetic-rounded-products panel](../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/panel.json)
now have a saved exact minimum certificate with a passing independent
verification record. The read-only binding audit passed. This is a
composition of recorded outcomes, not a cold replay, a single uniformly
successful algorithm, or evidence for the unrestricted QP objective.

| Index | Original input ID | Ring degree / real dimension | Minimum squared length | Primary certificate |
|---:|---|---:|---:|---|
| 0 | regression-n4-q4 | 4 / 8 | 6 | [Basis-direction products](../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/run/case_0.json) |
| 1 | coupled-free-n8 | 8 / 16 | 2 | [Basis-direction products](../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/run/case_1.json) |
| 2 | dense-graph-n8-q4 | 8 / 16 | 6 | [Mod-four support/sign lift](../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/run/result.json) |
| 3 | coupled-graph-n16-q8 | 16 / 32 | 44 | [Exact original-Gram enumeration](../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-exact-gram-fallback/run/producer.json) |
| 4 | finite-index-n8-p17 | 8 / 16 | 2 | [Basis-direction products](../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/run/case_4.json) |
| 5 | finite-index-n16-p97 | 16 / 32 | 3 | [Basis-direction products](../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/run/case_5.json) |
| 6 | nonfree-U193-plus-scaled-R | 32 / 64 | 3 | [Orthogonal direct-sum readout](../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/run/case_6.json) |
| 7 | nonfree-U193-plus-U193 | 32 / 64 | 3 | [Orthogonal direct-sum readout](../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/run/case_7.json) |

The [machine-readable binding report](../../../code/research-audits/global-unconditional-audit-2026-12-06/eight_case_portfolio_bindings.json)
records every original ID, degree, dimension and minimum; exact equality of
the original G,J input; certificate, input, aggregate-result, independent
result and freeze hashes; process-status bindings; and the original-coordinate
witness with its directly checked energy. Every primary independent result
has a stored input/result or freeze/result SHA binding that was checked.

The audit verified all 141 hash entries in five frozen manifests (some paths
occur in more than one manifest), read 140 distinct files totaling
21,174,072 bytes, and directly evaluated ten saved witnesses against their
original Grams. Eight are the primary witnesses above; two are alternate
case-5 witnesses. Original case 5 also has matching minimum-3 certificates
in [the earlier arithmetic processor](../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/case_5.json)
and [the orthogonal-sum processor](../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/run/case_5.json).
The earlier arithmetic verifier records case/construction bindings rather
than an aggregate-result SHA; the report explicitly distinguishes this
weaker historical binding format for that additional, nonprimary record.

The new audit took 0.704314 seconds internally. Its
[standalone source](../../../code/research-audits/global-unconditional-audit-2026-12-06/bind_eight_case_portfolio.py) imports only standard
library modules. It reads saved data, checks hashes/input equality/statuses,
and evaluates the written witnesses; it invokes no solver, optimizer,
producer or historical checker. Lower-bound correctness here is inherited
from the passing exact-certificate checks, not reconstructed anew by these
ten upper-bound witness evaluations. The report is a new exclusive file;
no frozen source, result, failed attempt or UNKNOWN status was overwritten.

The difficult final case used 790,092 exact enumeration nodes and an
independent complete-tree replay, as recorded in its
[separate scope and cost report](coupled-exact-gram-fallback/README.md).
Eight-of-eight therefore describes this finite composed portfolio only.
It does not turn earlier individual UNKNOWN rows into successes, eliminate
the failed work, establish a cold acquisition cost for this portfolio, or
prove a uniform quasipolynomial bound.

Bindings:

    original arithmetic-rounded-products/panel.json
      116872eefb17b8cffb068965c6a1ec7ce9145384647634c6c44a4f34817e8888
    bind_eight_case_portfolio.py
      2da8bb45b2a1c7aaa0126cfa5fb10d3d7afcc6913576396f9647583e96dccc9a
    eight_case_portfolio_bindings.json
      8c51eeed50225fe15ae1940bd146f8e4ba170fe99bb0da866cfbee71980af447
