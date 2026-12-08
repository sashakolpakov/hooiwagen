# Exact finite small-index coverage arithmetic

Reuse the already frozen and independently checked relative class numbers in
descent-class-count/results.json. Do not recompute class numbers or enumerate
ideals. For each recorded n at least 32 and c=2,100 compute the largest integer
X with 4*c*X^2<h_minus. The previously proved ideal count <4X^2 then certifies
that fewer than 1/c of ordinary unitary classes can admit any norm-one scalar
chart with intersection index at most X. Store the exact rational bound and
also a convenient power-of-two X giving the same guarantee.

Freeze source hashes and checker before this integer-arithmetic-only run,
with a 30-second process limit. No claim about arbitrary arithmetic aggregation
or efficient selection of a typical class follows from these thresholds.
