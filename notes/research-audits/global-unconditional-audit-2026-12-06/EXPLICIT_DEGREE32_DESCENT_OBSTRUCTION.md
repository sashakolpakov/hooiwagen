# A concrete ideal for which every scalar chart fails every proper standard cut

Let R=Z[zeta_64], P=(193,zeta_64-94), and I=P/bar(P), with its canonical
coefficient metric q_0(x)=Tr(x bar(x))/32. This particular rank-one lattice
admits no passing instance of the relative-denominator descent test to any
proper standard degree m in {1,2,4,8,16}, even after an arbitrary nonzero field
scalar change of chart. It cannot begin a chain of these passing tests.

This is a counterexample to coverage of this specific descent test. Its minimum
is already known; the statement is not a hardness result for SVP.

## Exact input and previously certified facts

[WITTPIC_ALLOCATION, the unconditional order-17 example](../../WITTPIC_ALLOCATION.md)
defines exactly this ideal, with conjugate root 154 modulo 193. Its rational
coefficient basis and witnesses are in
[nonfree_class_data.json](../../../code/experiments/nonfree_class_data.json).
The unconditional verifier [nonfree_class.py](../../../code/experiments/nonfree_class.py)
checks ideal equality by residue/Hensel containment and matching index, and
records [nonfree_class.json](../../../code/experiments/nonfree_class.json). Its facts are:

- I bar(I)=R, and the coefficient Gram is integral with determinant 1.
- Complete rational-LDL enumeration through squared energy 2 found only zero
  in 63,289 visited nodes; a recorded integral-coordinate witness has energy 3.
  Hence mu(I,q_0)=3 and its squared determinant scale g_full is 1.
- An explicit beta generates P^17, verified by norm 193^17 and Hensel
  containment. Thus I^17=(beta/bar(beta)) has a norm-one generator.
- Absence of norm-one vectors makes the polarized class nontrivial. If I
  were ordinary-principal, I^2 would have a norm-one generator; combining
  powers with 17-8*2=1 would give one for I. Its ordinary class therefore has
  order exactly 17. This ordinary-principality step is explicitly proved in
  WITTPIC_ALLOCATION; it is not inferred by identifying polarized and ordinary
  class groups.

The archived base computations certify h_m=1 for m=1,2,4,8,16. Degree one is
rational; the other four have PARI bnfcertify=1 in
[descent-class-count/results.json](../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/results.json).
All were separately recomputed and certified in
[independent_results.json](../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/independent_results.json).
These are full ordinary class numbers, not only relative class numbers.

The accompanying [arithmetic replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/explicit_degree32_descent_check.py) checks
the stored basis, determinant, energy-three witness, ideal containment, power
certificate and ledger consistency without repeating SVP enumeration or
class-number computation. It records source hashes and identifies the reused
energy-two absence result.

## Excluding m=2,4,8,16 in every chart

Suppose a scalar chart zI passes a cut to K_m. Put U=(zI) intersect K_m and
V=R U. At field rank one the determinant correction equals the annihilator:

    D=V (zI)^(-1)=Ann(zI/V).

The denominator gate, with delta in {1/2,1}, requires

    N(D) <= 2^(delta*32/(4m)) <= 2^(8/m) <=16.

Every odd prime ideal of R has norm p^f congruent to 1 modulo 64, because its
residue field contains a primitive 64th root. Its norm is therefore at least
65. Every integral ideal of norm at most 16 is consequently supported only at
the unique prime above two, the principal ideal (1-zeta_64). Thus every possible
D is principal, including D=R.

Since h_m=1, U and its extension V are principal. The class identity
[I]=[V][D]^(-1) would make [I] trivial, contradicting its exact order 17.
Multiplication by z does not affect this ordinary class identity. This excludes
all scalar charts at these four cuts without needing the metric comparison
or generator-count condition.

## Excluding m=1 in every chart

At m=1 the correction-norm allowance can reach 256, so the preceding small-ideal
argument alone is insufficient. Instead use the necessary normalized-minimum
bound from the source theorem's
[chart-optimization section](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md#optimizing-the-choice-of-chart):

    mu(L,H)/g_full(L,H) <= delta^(-1) r m 2^(2W/n).

For r=m=1, n=32 and W<=delta*32/4, this becomes

    3 <= delta^(-1) 2^(delta/2).

For delta=1 the right side is sqrt(2)<3. For delta=1/2 it is
2*2^(1/4)<3, with the exact fourth-power comparison 32<81. Both contradict
the known normalized minimum 3. This bound also applies when the quotient
is zero; no nontrivial-annihilator assumption is needed. A chart change
transports the metric and preserves both the minimum and physical determinant
scale.

## Scope

All five proper standard dyadic subfields are covered, including the rational
endpoint. The proof permits every nonzero scalar chart and uses no asymptotic
class count. It only rules out the stated sufficient test with its prescribed
delta choices. Other descent criteria, enlarged module ranks, and direct
global solvers remain outside the claim. No fresh coefficient-ball enumeration
was performed. The root, practical-check and proof-audit agents independently
checked the class and metric arguments.
