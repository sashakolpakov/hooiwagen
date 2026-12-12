# Frozen marked-Gram strict-improvement pruning ablation

This is an isolated extension of `public-line-cone/gp_exact_search.py`.
Preserve all earlier sources and measurements. Four modes share one verified
LLL basis and rational square completion per fixture, and retain the same
ascending integer visit order:

0. Existing strict-improvement LDL search, with the new checkpoint and counters.
1. Global energy grid and Smith determinantal-divisor lower certificate.
2. Mode 1 plus the exact affine-prefix energy progression.
3. Mode 2 plus the exact lag-n/4 Fischer correlation cut when n >= 4.

The sole exception to LLL preparation is the first ordinary 3D control:
use its written identity basis in all four modes so that its explicitly
specified modulus-two suffix remains at the intended position. Every
substantive marked fixture uses LLL; this exception tests the arithmetic rule.

The affine progression is inherited from
`experiments/odd_dual_certificate.py:affine_energy_progression`; this is an
integration experiment, not a new arithmetic lemma. Root and proof auditor
independently review the marked determinant/Fischer argument. No method has a
quasipolynomial search-tree bound.

Inputs are explicit integral G,J; no short vector or native ideal chart is
given to the optimizer. Check positive definiteness, unimodularity of the LLL
change, the exact rational decomposition, J^n=-I, and J^T G J=G. For marked
inputs use delta_n(G), the product of the n smallest Smith invariants. For the
unmarked ordinary control use only the universal positive integral floor 1.

Fixed cases, in this order: the 3D ordinary Gram
[[6,0,2],[0,6,2],[2,2,5]]; the genuine degree-32/dimension-64 even minimum-six
fixture `fresh32()` from `experiments/one_word_lll_selector.gp`; the degree-16
norm-97 metric from `experiments/dyadic_counterexample.json`; that metric under
a fixed large unimodular shear; that metric multiplied by 2^128+51; the
unimodular nonprincipal degree-32 I193 Gram from `experiments/nonfree_class.json`;
the archived dense degree-8 Q16 graph; and degree-four negacyclic metrics
G=A I+t(J+J^T) for (A,t)=(11,4),(101,11). There is no finite minimum-22 claim.
The shear is the product of the sixteen column additions
column_i += (-1)^i (2^64+13) column_(i+1 mod16), in increasing i.

First construct only the fixture matrices, with no SVP calls. Write all
sources, exact panel, provenance and hashes; obtain parent/auditor code review
before timing. Do not tune the cases, order, thresholds or any seed after
seeing results. Reference minima are used only in output verification.

Hard limits: 10 seconds for each shared fixture preparation, 3 seconds for
each mode, 100,000 enumeration nodes per mode, and 150 seconds for the entire
panel plus independent checks. A 2.70-second GP soft deadline leaves room to
return exact counters before the 3-second process-group kill. Preserve all
failures, incomplete results and unstarted cases if the aggregate cap expires.

Every mode atomically replaces an incumbent checkpoint after each completed
improvement, containing both its integer witness and exact energy. A hard kill
returns the last complete verified checkpoint, never a bare claimed bound.
Hard-kill operation counters are explicitly only a lower bound if the final
record was not written. Soft stops retain complete executed-work counters.

Record shared preparation and Smith/Fischer setup separately; node visits,
candidate attempts, dynamic cap tightenings, rejection reasons, all incumbent
updates, checkpoint publications, and all time limits. Compare complete minima
and validate every returned witness in the original Gram. Incomplete results
do not certify the reference minimum, even if their incumbent equals it.

Independent bounded box enumeration checks the ordinary and two degree-four
controls, including every point through their initial basis bound. For the
ordinary control also enumerate the nonempty fixed-suffix ball through 11
with the third coordinate fixed to 1 (zero-based x_2=1): its prefix progression
has modulus 2 while global content is 1.
Check all accepted completions, so this is not merely an empty-branch test.
Sweep node limits 0 through 8 on the ordinary control to check incumbent
atomicity. For these unit checks only, initialize with the largest-energy
verified reduced basis column, so improvements and interrupted improvements
are exercised; the main matched panel always starts with the cheapest column.
Also check the all-rank Smith formula directly on diag(I4,100 I4) and
diag(2 I4,6 I4), whose delta_4 values are 1 and 16 respectively.
