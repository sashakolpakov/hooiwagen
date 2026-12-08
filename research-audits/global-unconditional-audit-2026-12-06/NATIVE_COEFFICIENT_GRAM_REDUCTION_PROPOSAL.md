# Proposed native reduction of the saved complete coefficient Gram

Findings and design only. No FLINT import, candidate arithmetic, native
reduction, producer, checker or historical verifier was run. No frozen
source was changed. A separate reviewed/sealed operation would be needed
before execution.

## Documented interface and repository antecedent

The installed package metadata, read as text, identifies python-flint
0.9.0; its installed fmpz_mat.pyi exposes `lll` with transform, delta,
eta, rep and gram arguments. The [0.9.0 API documentation](https://python-flint.readthedocs.io/en/latest/fmpz_mat.html#flint.fmpz_mat.lll)
documents a returned transform. More decisively, the
[pinned 0.9.0 implementation](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/fmpz_mat.pyx#L758-L805)
maps `rep="gram"` to FLINT's GRAM representation, initializes the
transform as an identity matrix, and calls the native reducer.

[FLINT's interface documentation](https://flintlib.org/doc/fmpz_lll/index.html)
distinguishes Gram input from an integer basis. Its `gram` argument
chooses how inner products of a BASIS are maintained; it does not
select the input representation. The native routine may use floating
Gram--Schmidt internally. Exact postchecks below certify the result
independently of that internal strategy.

The installed wheel's text metadata identifies its bundled FLINT source as
3.6.0; static `otool -L` inspection binds the extension to its bundled
`libflint.24.0.dylib`. No library was loaded. The pinned
[3.6.0 double-precision implementation](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz_lll/lll_d.c#L710-L719)
and [multiprecision implementation](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz_lll/lll_mpf.c#L566-L575)
both explicitly copy the lower Gram triangle to the upper triangle on
normal return. Thus these completed paths return a full symmetric Gram;
the lower-triangle-only convention is internal, not the completed result.
The wrapper routes GRAM input to these paths. An interrupted or failed
native operation supplies no such result. The certificate below still
reconstructs its own full Gram from the returned transform, so it does not
depend on undocumented intermediate buffer contents or another version's
triangle policy.

The repository already calls native LLL in
[joint-row-search/search.py](joint-row-search/search.py:65), and related
nonprimitive assessment sources. Those calls receive an INTEGER BASIS
and set `gram="exact"`; they are not examples of direct Gram input.
Passing the saved coefficient Gram with the default `rep="zbasis"`
would reduce a different lattice, effectively using its Euclidean row
metric, and would be incorrect for this proposal.

## Why this is a distinct useful continuation

The [saved acquisition report](unary-trace-square-acquisition/README.md)
records that degree32 coefficient reduction stopped at index6 under
its ten-second soft limit, after313 Gram--Schmidt recomputations. Its
unimodular partial basis was valid and every resulting row was tested.
All-powers refusal of those listed directions says nothing about other
integer combinations in the already acquired coefficient lattice.

The immutable case record contains the COMPLETE original `trace_gram`,
the complete coefficient dual basis, the value-module basis, field
kernel, original G/J/cap and provenance. Native reduction can therefore
operate on precisely the same input-derived coefficient lattice. It
does not require a larger polynomial bank, a new chart, an ideal oracle,
a supplied direction, or rerunning the old acquisition/LLL executable.

## One bounded operation and exact acceptance

Bind the degree32 case and all earlier PASS/source records. Let T be
its positive rational coefficient trace Gram and Lambda its coefficient
basis, with columns in the acquired field-coordinate convention.
Verify the original unary root-isometry identity in the written
Hermitian chart before using the exact structural gate below.

1. Clear ALL Gram denominators by their lcm d. Optionally divide the
   resulting integer matrix by the gcd c of ALL its entries, recording
   d,c. Set G_int=(d/c)T. This is a positive scalar rescaling, not an
   approximation or a change of the coefficient lattice.
2. Make ONE native Gram-input call requesting its transform. The fixed
   exact-binary parameter pair is delta=127/128, eta=33/64; it satisfies
   1/4<delta<1 and 1/2<eta<sqrt(delta). Freeze one parameter pair before
   running; no alternative decimal parameter pair is proposed here.
3. Require an integer square U with det(U)=+1 or -1. Independently form
   the full symmetric G_red=U G_int U^T exactly, and use G_red for every
   subsequent calculation. Verify positivity and compute rational
   Gram--Schmidt data once. Check every size inequality
   |mu_ij|<=eta and every Lovasz inequality
   b_i^* >=(delta-mu_(i,i-1)^2)*b_(i-1)^* exactly. A native return alone
   is not the independent reducedness certificate. Preserve the native
   returned buffer separately. Under the pinned 3.6.0 implementation its
   full equality to G_red is an additional API diagnostic; the mathematical
   certificate is U and the reconstructed G_red. Do not treat stale or
   unspecified upper-triangle data from a different backend version as a
   failure of an otherwise exact transform/reducedness certificate.
4. Transport the coefficient basis as Lambda_new=Lambda U^T. Evaluate
   ALL32 resulting coefficient rows, in returned order. For each row
   recompute its full ideal image of the inherited value module and
   its original-cap SHARP score using the reviewed
   [intrinsic original-field theorem](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md).
   In particular, form u and tau(u) in the original E^+, select the
   larger conjugate in every automorphism pair by exact real signs,
   multiply inside E^+, and compare B^(2m)*C_f/Norm(J_f)-1 exactly.
   Exact coefficient-zero tests resolve equality; certified root
   refinement or exact Sturm--Tarski signs resolve nonzero values.
   There is no mathematical fixed-precision UNKNOWN or power menu in
   this gate. Optional Fock diagnostics must be separately declared
   in the protocol. Retain every row and decision before selecting a
   readout. Do not infer success from short trace length, native
   reducedness, or a floating estimate.
5. Only after the fixed row schedule completes, apply the already
   reviewed original-quadratic readout. Two F-independent accepted rows
   exclude the cap; otherwise use the first accepted row, full field
   square-root decisions, freshly saturated original children and their
   verified J-isometry. Any further power menu or child-search budget
   would need to be fixed in that new protocol; none is assumed here.

The native call should run in its own bounded process because it has no
promised Python-level intermediate transform. Publish the returned U,
reconstructed G_red and native-buffer diagnostic immediately after exact
checks, before later field work.
A timeout supplies no partial native basis and retains the inherited
interval. Publish independent check failures and all completed row files;
do not retry with altered parameters or caps within this fixed operation.
Exact sign/refinement also runs under an external process budget. A
timeout records an INCOMPLETE computation and its available checkpoint;
it is not a sign result, equality, or mathematical refusal. Do not
select readout until the prescribed all-row decision schedule completes.

The precise wall-time caps remain to be chosen before any source seal.
Charge loading/validation, denominator/content arithmetic, native time,
one exact reducedness verification, every ideal/norm test, all readout,
and original-word checks. Record native memory measurements separately
from output bit lengths. Do not invent internal LLL iteration counts
from the Python call. The previous acquisition and power costs remain
inherited pipeline costs rather than being described as a cold run.

The proposal can improve an incomplete reduction using an already
documented backend. It does not guarantee completion within a chosen
budget, a passing row, optimal coefficient selection, or uniform SVP
coverage. No native reduction or new candidate test has been attempted.
