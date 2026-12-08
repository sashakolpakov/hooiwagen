# Post hoc integer-tail optimization

This optimization was designed after the frozen first panel. It changes the
arithmetic used to check the same cones, without changing the separator,
inequalities, row order, enumeration order, fixtures or basis proposal.

Run lex mode on the same ten frozen fixtures, with a 100,000-node limit and a
separate 20-second process cap each. Report preparation, setup and enumeration
separately. Every completed run must reproduce the frozen lex minimum, complete
shell hash, verified basis hash and all search counters exactly. Preserve all
failures. Do not overwrite the first panel's results or freeze manifest.

For each rational cone row b, choose a positive integer scale M clearing every
b_i L[j,i] for j>=i. In particular M b_i is integral because L[i,i]=1. Every
scaled contribution (M b_i) r_i is therefore an integer on an integer suffix.
Maintain the sum for assigned coordinates by exact integer additions and undo.
Multiply the strict lex threshold by M and its free quadratic bound by M^2.
For positive gap, compare rational products by integer cross multiplication.
Positive scaling and exact comparisons preserve every original prune decision.
The least common multiple has polynomial written length in the input rows.
No new runtime exponent or quasipolynomial guarantee is claimed.
