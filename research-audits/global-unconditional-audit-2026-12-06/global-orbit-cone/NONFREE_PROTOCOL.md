# Additional known nonprincipal-source check

Use the existing degree-32 ideal I=(193,X-94) from SCALAR_GRAPH_FRAME_INDEX.md,
with ordinary coefficient metric. Its class certificate is cited there; this
test does not reprove nonprincipality. Construct ordinary integer basis B,
G=B^T B and J=B^-1 J0 B; check integrality and invariance. Supply only G,J to
the generic solver. The known trinomial 1+X^15+X^18 has energy three; do not
pass it as an incumbent. Use verified LLL and a basis column instead.

Run original no-cone and strict lex-cone methods in separate processes, each
with 20 seconds and 100,000 nodes. Preserve failures; compare complete shells
if both finish. This known fixture was selected after the ten-case panel. It
is not a fresh distribution or empirical worst-case claim.
