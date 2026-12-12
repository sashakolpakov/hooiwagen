# Global search continuation: what changed and what remains unproved

The previous turn produced genuine proof checks and an implementation
improvement, so it was progress. This continuation keeps the unrestricted
goal intact. **No quantum quasipolynomial algorithm has been established.**
The new code enlarges the practical input interface, but its search can still
be exponential. Neither that code nor the new negative test counts as completion.

## General marked-input implementation

The [integer orbit-cone solver](global-orbit-cone/README.md) takes the original
integral Gram and compatible dyadic action, including nonfree marked modules.
It uses exact LLL, a basis-column incumbent, and rational LDL enumeration.
No hidden coefficient chart or exact-SVP oracle is used in initialization.
Global linear cuts select one representative of every scalar orbit; exact
continuous ellipsoid bounds reject impossible prefixes.

The first implementation reduced nodes but lost wall time. After diagnosing
the rational-arithmetic overhead, we cleared denominators and maintained the
same linear readings incrementally as integers. The search order, tests,
nodes and complete answers remain identical. On the ten-case comparison,
setup plus enumeration fell from 1.016 seconds to 0.220 seconds; ordinary
enumeration took 0.315 seconds. Some individual cases remain slower.

On a separate known degree-32 nonprincipal ideal, all versions certify minimum
three and the same 192 shortest vectors. The cuts reduce 34,267 nodes to 1,838;
integer setup plus enumeration takes 0.557 seconds versus 2.680 seconds for
ordinary enumeration. Common preparation is separately reported. These are
single observations on selected fixtures, not uniform performance guarantees.

The root independently compared eight additional coupled invariant metrics
against the earlier enumerator (56 mode/budget checks). The integer version
also passed 30 extra equivalence checks, including 20 budget stops. Full
protocols, original slower timings and hashes remain available.

## General coefficient-graph search

[The one-witness API](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_search_v2.py) accepts arbitrary rectangular
polynomial multipliers and moduli in the ordinary graph metric. It removes the
earlier half-prefix restriction, uses exact centered fibers and signed-rotation
representatives, and searches both orientations through half the energy cap
when an inverse is computed and verified. A safe fallback handles rectangular
or unverified-inverse cases. Strict-improvement search avoids the extra cost of
requesting every shortest vector.

All 292 independent small minimum/witness comparisons and 1,200 tiny-budget
checks pass. The root checked 30 additional degree-four/eight scalar cases.
A budget-interruption witness bug in the first prototype was found, reproduced
and corrected; the original eight failed checks are retained as historical
evidence, and the corrected API always returns an attaining incumbent.

The broader frozen full-shell panel remains mixed: eight of thirteen orbit
searches completed, compared with ten for the existing exact verifier. All
completed answers agree. Five work-cap failures remain recorded. The later
search-only examples improve work counts without establishing coverage of
those failed cases. [Evidence and failures](GLOBAL_GRAPH_AUDIT.md) ·
[Search-only proof and checks](SEARCH_ONLY_AUDIT.md).

## Socratic challenge: can full-field arithmetic price a whole prefix?

**Root:** The repository already defeats collections of small congruence and
projection bounds. Can a determinant ideal retain genuinely global information?

**Peer:** For anchor v, a prefix gives an affine determinant coset. Its generated
ideal, combined with the geometric mean of the Hermitian profile of v, gives
a valid lower bound for every noncollinear completion. Zero determinant must
be checked separately. This is outside the small-projection argument.

**Root:** Does it reject the known mixed graph, even if a true minimum is supplied
as anchor? Are the profile and the affine membership tested independently?

An initial apparent success failed the necessary check that the profile's
constant coefficient equals physical energy. Correct explicit conjugation
removes that success. The corrected PARI computation and the root's independent
coefficient/SymPy/HNF computation agree: **none of the 256 prefixes is rejected**.
All sixteen shortest anchors are one scalar orbit, so they provide the same
test rather than sixteen independent choices. The lost affine information
cannot be recovered merely by replacing the coset with its generated ideal.
[Full argument](DETERMINANT_PREFIX_AUDIT.md) ·
[Independent executable](../../../code/research-audits/global-unconditional-audit-2026-12-06/check_determinant_prefix_independent.py) ·
[Independent result](../../../code/research-audits/global-unconditional-audit-2026-12-06/determinant_prefix_independent.json).

**Agreed implication:** Exact arithmetic and global symmetry are useful, but
they have not bounded the surviving search. Retaining affine determinant
information by an arbitrary-metric unary CVP call would assume another
unpriced optimizer. A successful next step must implement that aggregation,
or a different minimum-bearing operation, with a uniform total-work bound.
The original goal remains active and unresolved.

The [next Socratic round](RECONSTRUCTION_AND_CERTIFICATES.md) checks a structural
limit of the public inverse-row method, composes class-independent line
recovery with this marked enumerator, and tests an exact arithmetic
infeasibility-certificate formulation. None supplies the still-missing
uniform global search bound.
