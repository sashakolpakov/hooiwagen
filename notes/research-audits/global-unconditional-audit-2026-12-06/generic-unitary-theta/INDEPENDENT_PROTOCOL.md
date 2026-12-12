# Independent ordinary-enumeration control

Compare the three frozen tiny bases in tiny_fixtures.json with the saved generic
run run_20261206T223906_637674Z.json. Use no imports from solver.py and do not
rerun that solver. Construct each rational Gram directly from the written basis,
then use the pre-existing exact_gram_ball.gp operation: verified unimodular LLL
reduction, rational square completion and exact integer square-root bounds.
Enumerate the complete ordinary Gram ball through the frozen cap 2, including
zero and both signs. Check every returned integral basis-coordinate vector,
its exact physical energy, uniqueness and the resulting theta coefficients.

Separately validate every witness in all five saved cases, including the two
degree-32 inputs, by multiplying its claimed integral original-basis coordinates
by the exact rational input matrix and checking energy. No degree-32 ball is
enumerated. Report baseline-eligible versus actually occupied cosets from the
saved per-orbit results without acquiring any new cosets.

Freeze this protocol, the independent checker, the exact GP helper, both fixture
files and the saved generic output before the check. The GP subprocess for all
three tiny balls has one 30-second cap. Preserve failures, and do not modify
the solver, fixtures or existing run output.
