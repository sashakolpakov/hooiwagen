# Independent arithmetic check of the large-prime aggregates

The root reviewer read both implementations and independently checked the
moment formulas, centered-coordinate event formulas, and integer bounds.
[The separate review program](../../../code/research-audits/global-unconditional-audit-2026-12-06/review_theta_aggregates.py) imports their
arithmetic functions but does not run their result-writing entry points.
The [review output](../../../code/research-audits/global-unconditional-audit-2026-12-06/theta_aggregates_root_review.json) records the source and
archived-result hashes; those files were not modified.

The review passed 1,000 literal weighted-floor-sum comparisons, including
negative slopes and offsets, and complete-residue first/second-moment checks
at degrees 2, 4, 8 and 32. It reproduced the archived degree-128 exact moments
using Euclidean recursion, with no large-prime residue enumeration. Independent
rational arithmetic gives the same lower bound of 16,368,022 scalar orbits
whose centered baseline is at most 16.

An independent computation of the 128 centered slopes gives 126,291,913,046
coordinate events with multiplicity and at least 2,146,503,342 intervals if
all coordinate floors must remain constant on each interval. Another 384
rank/select checks verify both the selected event and its preceding integer.
The first-moment argument independently gives at least 4,846,754 distinct
truncated raw cost responses. The entire review took about two seconds.

These are bounds on the specified descriptions and summaries. Distinct raw
responses need not remain distinct after the integer-energy filter; moments
do not identify a minimum-bearing coset. No large-prime theta coefficient was
computed by this review.

A protocol discrepancy was found and retained: the window protocol lists
five tiny cases, but its frozen program and output execute four. Their 468
checks are correctly counted. The README now states the omission; no fifth
case or successful execution was fabricated, and no frozen record was replaced.
