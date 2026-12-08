# Exact class-count checks

The verified finite result is in [the first-cut coverage note](../ALL_CHART_FIRST_CUT_COVERAGE.md).
It bounds one specified descent test; it neither solves nor proves hardness of
unrestricted SVP.

The original [protocol](PROTOCOL.md), [program](count.py) and [results](results.json)
are frozen. A later [protocol](ALL_CUTS_PROTOCOL.md) and [program](all_cuts.py)
use the proved odd-class-number theorem to obtain stronger
[separately recorded bounds](all_cuts_results.json). Neither program overwrites
its output. Reproduction requires a separate copy of the directory and linked
sources, with only the copied output files removed first.

The [independent audit](INDEPENDENT_AUDIT.md) explains the separate arithmetic
and proof checks. Its [first checker](independent_check.py) recomputes class
numbers and graph-chart data; its [second checker](independent_all_cuts_check.py)
checks the stronger ratios. Their [first results](independent_results.json) and
[second results](independent_all_cuts_results.json) retain source hashes.

Dependencies are Python, python-flint and PARI/GP. No large-degree class-group
computation, vector enumeration, floating logarithm or quantum routine is used.
The small full class numbers are accepted only after `bnfcertify` succeeds.
