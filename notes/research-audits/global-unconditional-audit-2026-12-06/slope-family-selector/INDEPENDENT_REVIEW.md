# Independent review of the frozen slope selector

The sole frozen run passed in 2.935153 seconds, including process startup
and the independent checker. Post-run read-only review verifies all nine
frozen hashes and the checker's panel, result and source bindings. Neither
the selector nor the checker was rerun.

The independent checker imports neither the constructor/solver nor
Sympy. It rebuilds all 25 physical quartics from the cyclotomic norm,
checks the rank-nine column quotient, rational relation annihilators,
both directions of every polynomial-ideal certificate, exact algebraic
roots and intervals, and saturated integer line bases with their original
metric and action. It also reproduces the certificate counters and the
reported input/output rational bit maxima.

For the main supplied relation space, the acquired equations reduce to
b=0 and a^2=2, giving two E-lines. Both displayed relation rows have
tensor rank two. More strongly, their even/odd pencil has determinant
2u^2-v^2, so no nonzero rational combination is a pure tensor. The
algebraic common-parameter family nevertheless supplies the successful
relation and line cover. The specialized family is not silently treated
as an ordinary field norm whose parameter coefficients are conjugated.

The independent complete cap-three reference has 577 words. Its main
relation zero set contains 17, including the origin, exactly matching
the decoded cover; the infinity case contains 65. The empty relation
space still contains all 577 words and correctly reports only failure
to find a family member. Equation, line and sample corruptions are all
rejected.

This control acquires a family member from an explicitly supplied
rational relation space. It does not acquire that relation space from a
compact profile, and supplies no unconditional global SVP coverage.
