# Reconstruction scope and a global certificate experiment

The original unrestricted exact-SVP goal remains unresolved. This round
checked a structural coverage claim, composed an existing line-recovery
theorem with the general marked enumerator, and tested a different way to
certify global nonexistence. No conditional statement below is counted as
completion, and no quantum routine was executed.

## Socratic exchange: what does the public inverse actually recover?

**Root:** The new companion construction recovers very large structured
examples directly from the public multiplier. Can its successful certificate
also retain arbitrary source ideal classes?

**Practical reviewer and proof auditor, independently:** No. Its two integral
coordinates generate the unit ideal. Saturating their field line in a dyadic
graph multiplies them by a power of the principal prime above two. The
resulting line is therefore principal. The universal unary compiler preserves
the ideal class of its source on the line containing its shortest vectors.
Consequently the companion method's short-line test cannot pass on those
outputs when the source is nonprincipal.

**Root:** Does this invalidate the certificate or exclude other ways to
recover a line?

**Proof auditor:** Neither. The near-template certificate is correct on its
stated input class. Existing coefficientwise rational reconstruction can
recover a nonprincipal line, and exact dual HNF computes its full saturation
without requesting a generator. The remaining metric must still be optimized.

The [scope proof](COMPANION_RECONSTRUCTION_SCOPE.md) supplies the ideal-class
argument and separates line acquisition from unary minimization. It also
records that the class-independent reconstruction theorem already existed;
the new implementation is a composition, not a new reconstruction theorem.

## Exact implementation and its refusal cases

The [public-input solver](../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/solver_gp.py) receives only `n,Q,H`.
It proposes a rational slope, computes its saturated first-coordinate ideal,
and transports the physical coefficient metric and scalar action to an
integral Gram. An exact rational enumerator then searches that unary lattice.
If the unary squared minimum is `mu` and its Gram determinant is `Delta`, the
integer comparison

\[
\mu^n\Delta\le Q^{2n}
\]

certifies a global shortest witness in the original graph. Strict inequality
certifies that all graph minima lie on the selected line. At equality,
outside lines can tie. The certificate is sound for any proposed rational
slope, whether or not a reconstruction promise applies. An incomplete inner
search never establishes global optimality.

The root's [independent fixed panel](public-line-cone/INDEPENDENT_PROTOCOL.md)
checked 108 small public graphs against direct exhaustive residue search:
45 received correct global certificates and 63 were explicitly declined.
All 45 strict cases also matched the independent full-shell counts and
membership checks. Sixteen arbitrary fractional-slope saturation cases passed
1,609 complete residue-membership checks and independent index counts.
[Executable](../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/check_independent.py) ·
[Exact ledger](../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/independent_results.json).

The proof auditor separately checked 54 candidate lines, including wrong
slopes. All six passing global certificates were correct. Four were equality
cases; an explicit example has eight graph minima but only four on the
selected line. This verifies why a witness certificate at equality must not
be labeled a complete-shell certificate.
[Independent certificate check](../../../code/research-audits/global-unconditional-audit-2026-12-06/check_line_certificate.py) ·
[Results](../../../code/research-audits/global-unconditional-audit-2026-12-06/line_certificate_checks.json).

On the larger panel, line recovery succeeded on both degree-32 nonprincipal
inputs, but the Python orbit-cone search hit its ten-second cap. The subsequent
[GP backend](public-line-cone/V3_GP_PROTOCOL.md) uses verified rational square
completion and searches strict improvements, returning one witness. It
certified both inputs:

| Input | Modulus bits | Squared minimum | Whole-worker time |
| --- | ---: | ---: | ---: |
| New prescribed-prefix compiler output | 1,010 | 805,404,770 | 2.690 s |
| Existing public rational-line graph | 101 | 1,286 | 5.053 s |

Both saturated ideals have index 193 and equal the known nonprincipal source
ideal, checked after selection. The original timeouts and five difficult
graphs that declined the gate remain recorded. Backend and requested output
both changed: the GP version seeks one witness while the cone version sought
the full shell. These are selected post hoc measurements, not a controlled
speedup attribution or an unrestricted success rate.
[Full implementation report](public-line-cone/README.md) ·
[Frozen results](../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/v3_results.json).

The GP backend passed 16 small exact minimum comparisons, 48 node-budget
checks and a forced subprocess timeout. The root independently checked twelve
fresh positive integral Grams against exhaustive original-coordinate boxes
with inverse-Gram bounds; all passed.
[Independent root checks](../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_independent_results.json).
The initial post-selection HNF-domain errors and the later cross-library
integer comparison error are retained with their corrections. No failed
search has been reclassified as a completed certificate.

## Socratic exchange: can one certify a threshold without listing vectors?

**Peer:** After height compression, encode the exact bounded graph decision
using signed-magnitude Boolean bits, exact congruence equations and both
energy inequalities. A Sherali–Adams linear relaxation then retains joint
arithmetic moments. A uniform polylogarithmic certificate-depth theorem
would make these linear programs quasipolynomial in size.

**Root:** Is that theorem already proved? Does the repository's earlier
certificate obstruction refute it?

**Peer:** No uniform depth theorem is proved. The earlier
[odd-covector obstruction](../../ODD_DUAL_TRANSFERENCE_BOUNDARY.md) concerns
inequalities that discard exact integer levels. This Boolean encoding keeps
them, so that obstruction does not transfer automatically. Conversely,
eventual completeness of a hierarchy says nothing about the required depth.

The frozen diagnostic uses the homogeneous Gaussian-ring graph `Q=4`,
`H=1+2X`, and squared threshold three. Its exact minimum is four. Degrees two
and three admit rational feasible pseudomoments; degree four has an exact
Farkas infeasibility certificate. Every stored equality, multiplier sign
and inequality was checked over the rationals. Numerical LP was used only
to propose the certificates. The degree-four system has 794 moments, 579
equalities and 14,067 inequalities.
[Protocol](exact-arithmetic-sa/PROTOCOL.md) ·
[Executable](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/check.py) ·
[Certificates](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/results.json).

The proof auditor independently rebuilt the literal-polynomial rows by
inclusion–exclusion, checked all three rational artifacts, and exhausted all
4,096 Boolean assignments. All checks passed.
[Independent checker](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/independent_check.py) ·
[Independent results](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/independent_results.json).

This is a small correctness experiment for one fixed encoding. The modular
contradiction on this fixture also has an elementary direct proof, and adding
derived constraints can change the hierarchy depth. The experiment supplies
neither a growing-family lower bound nor the missing uniform upper bound.

Related [hierarchy lower bounds for decoding random LDPC codes](https://arxiv.org/abs/1410.4241)
concern nearest-codeword problems. We do not transfer them to homogeneous
cyclotomic first-minimum search. The required new result is still a uniform
bound for this exact target class, with all construction, arithmetic and
witness recovery costs included. Establishing that bound would be a new
theorem; assuming it does not meet the user's goal.

The peer's [precise certificate question](EXACT_ARITHMETIC_CERTIFICATE_QUESTION.md)
fixes the encoding, degree convention and proposed cost implication. It is
recorded as an open research question, not an established complexity result.

The root also challenged it with arbitrary-height scalar graphs `H=a`,
`Q=a^2`, `a=2^t`. The peer derived a degree-five refutation at threshold
`a^2-1`, uniformly in degree and height. The coordinate bounds force the
quotients to zero; localized identities `y_i=a*x_i` then contradict the
positive-energy constraint. The root checked the multiplier degrees and
positivity argument. This is an unconditional certificate family for easy
separable inputs. It neither supplies the global degree bound nor counts as
the requested unrestricted result.

The [next round](GLOBAL_CERTIFICATE_CONTINUATION.md) establishes a bound for
all homogeneous integer graphs, at degree `2B+4`. Its dependence on numerical
energy B remains the limitation; the unrestricted quasipolynomial objective
is unchanged.
