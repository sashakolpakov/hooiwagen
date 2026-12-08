# Independent checker: preserved, incomplete, unexecuted

The proposed native-sharp experiment was withdrawn before sealing or
execution after an independently checked determinant preflight proved
that every intrinsic quadratic direction fails at the chosen cap.
The mathematical gate is valid, but this particular input cannot pass it.

The saved `check_independent.py` is **not a completed executable**.
It has 839 lines, SHA-256
`ac4b7f2209f3e617c194f0ccb3f17d9c562fcbcff12617e7bad1ca627ad120e2`.
Its existing source contains:

- Isolated independent field, root, image-module and saturation utilities.
- Exact native transform, Gram and reducedness checks, without a native call.
- Rational signed-chain quotient/positive-scale identity verification,
  shared root-isolation verification and exact algebraic gate checks.
- Smith-index validation of complete value ideals and the four controls.
- Prepared-input, original-quadratic readout and stage-binding checks.

The last function is `verify_stage_records`. Full artifact orchestration,
corruption tests, result publication and `main` are absent. No `__main__`
entry point exists. These missing components must be implemented and
reviewed before the file could be used in another approved operation.
Do not describe this incomplete file as a certified runnable checker.

The parent statically read the mathematical core through `check_readout`
without finding a blocker. Subsequent stage-binding code has only been
written and syntax-parsed; there was no final whole-checker sign-off.
The fixed minimal polynomial construction uses explicit p8 followed by
p16=p8^2-2, independently of the producer's addition recurrence.

All 16 current Python sources passed `ast.parse` only. No source module
was imported, no fixture was constructed, and no native call, candidate,
root interval, field value or checker was evaluated. At preservation,
`panel.json`, `freeze.json` and `run/` were all absent. Historical
executables and frozen artifacts were not rerun or modified.

The preflight reads only the inherited case's saved original determinant
bound: lower 3, energy grid 1, at cap 8. The exact whole-pencil inequality
rho_2 >= (B/(2*det(G)^(1/n)))^(2m) then gives rho_2 >= (4/3)^16 > 1.
This excludes the proposed coefficient search and every pure power of
its directions. A subsequently derived, separate
[positive-quartic preflight](../INTRINSIC_TRACE_PREFLIGHT_INDEPENDENT_AUDIT.md)
also rules out the full bank (S²,SP,P²) on this input. Neither conclusion
is a claim about arbitrary enlarged or conditioned tensor banks.
