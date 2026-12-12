# Descent audit and exact neighbor theta computation

The unrestricted unconditional practical quasipolynomial exact-SVP result
remains unproved. This round independently audits the newest sufficient descent
test, proves how far it can cover arbitrary inputs, and checks both explicit
and finite counting consequences. It also tests whether sharing the preceding
arithmetic certificates makes their construction practical. These are verified
results within the audit, not a claim of completion.

The follow-up produced an executable positive result: exact theta counting and
witness recovery for supplied split-prime unitary neighbors, with independent
checks and subsecond runs on the degree-32 nonprincipal example. The final
section records its algorithm, evidence and scope.

## What the new descent theorem provides

The repository's [relative-denominator test](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md)
computes a lower-field intersection, its extended module, the quotient
annihilator, and a metric comparison. Passing the test proves that a child
minimum is a global minimum of the original lattice. Construction and checking
have polynomial bit cost in the stated dyadic presentation. A passing cut to
polylogarithmic ordinary dimension therefore gives an unconditional
quasipolynomial algorithm for that input family.

The [normal-form audit](RELATIVE_DESCENT_COMPUTATION_AUDIT.md) independently
checks the pseudo-HNF/pseudo-Smith cost and geometric argument. The missing
global claim is coverage: arbitrary input classes need not admit a passing
cut, even if a good chart could be found for free.

## The Socratic exchange and resulting checks

**Can searching all scalar charts make these reductions universal?**
The first answer was a complete-chain class count. Composing correction ideals
bounds their final norm, giving fewer than 4 h_m 2^(n/m) starting classes for
chains ending at degree m. This includes all chart and chain choices.
The root supplied the uniform bound zeta_K(2)<4; the peer and proof auditor
checked it independently. [Chain proof](RELATIVE_DESCENT_CHAIN_COVERAGE.md).

**Does the count survive modules that are not ideals?**
Yes. Local elementary divisors bound the determinant correction's norm by the
r-th power of the annihilator norm, canceling the gate's factor 1/r. The same
count applies to Steinitz classes at every fixed rank, including arbitrary
GL_r(K) charts. [General-rank proof](GENERAL_RANK_DESCENT_COVERAGE.md).

**Does that only exclude long chains, leaving the first cut unrestricted?**
The source acquired a stronger argument while this audit was in progress.
We checked its class-image claim rather than assume it. Weber's proved parity
theorem gives |H_n|=h_minus(n) and
|(1-tau)H_n|=h_minus(n)/h_minus(n/2). Every proper standard cut uses a correction
ideal of norm at most 2^(n/4) and the same image under 1-tau. There is no extra
union factor for the child degrees. [Finite theorem](ALL_CHART_FIRST_CUT_COVERAGE.md).

Exact computation and independent checks give these upper bounds on the
fraction of unitary Steinitz classes that can pass even one proper first cut:
2^(-43) at degree 512, 2^(-216) at 1024, 2^(-689) at 2048, and 2^(-1891) at 4096.
These concern this test, not general SVP hardness. The class-number computation
through degree 4096 took 1.626 seconds in the recorded run.
[Protocols, code, hashes and independent review](descent-class-count/README.md).

**Can we identify an actual input, rather than only count omitted classes?**
Yes. For the existing degree-32 unitary ideal
I=(193,zeta_64-94)/(193,zeta_64-154), every scalar chart fails every proper
standard cut. Its verified minimum is three and Gram determinant is one.
At child degrees 2, 4, 8 and 16, every permitted correction ideal is principal
and cannot cancel its ordinary order-17 class. At degree one, the necessary
normalized-minimum inequality would force 3<=2*2^(1/4), which is false.
[Explicit obstruction](EXPLICIT_DEGREE32_DESCENT_OBSTRUCTION.md).

The arithmetic replay rechecked the ideal, determinant, witness and order
certificate. It reused the certified absence of vectors through energy two;
it did not run a new SVP enumeration. The ordinary-class argument explicitly
distinguishes ordinary and polarized principality.

**What happens on the dense coefficient graph from the previous experiments?**
The natural physical chart passes only exact modular subfield extensions.
Changing to the obvious free graph basis makes the annihilator trivial, but
its metric comparison fails whenever the integral row has foreign subfield
coefficients. All degree-8 example calculations were checked exactly. These
two chart calculations do not exclude arbitrary full-field basis changes on
that free graph. [Proof and data](GRAPH_RELATIVE_DESCENT_SCOPE.md).

**Could a proof DAG make the earlier degree-2B+4 certificate practical?**
Reusing scalar positional-integrality proofs is valid, but it does not batch
the physical support/sign assignments. At the fixed degree-8, modulus-16,
energy-26 threshold, an exact recurrence counts 56,967,553,920 nonzero physical
words. This counts contexts in the literal unpruned construction, not a lower
bound on other proof DAGs. Keeping syndrome and energy as states reproduces
the existing exact dynamic program. No enormous LP or coefficient-ball run
was launched. [Counts and scope](SA_DAG_COST_ASSESSMENT.md).

**Could exact sparse Hermitian profiles avoid physical enumeration?**
For almost every canonical unitary class, every shortest profile needs linearly
many active real power-basis lags. Allowing at most (1/4-epsilon)n lags covers
only an exp(-epsilon*n*log(n)+O(n)) fraction of the classes. The proof uses
positivity, coefficient bounds and ideal divisors and survives isometric
scalar recharting. Dense profiles may still have short arithmetic descriptions
or low-degree proofs; this gives no SA-degree lower bound.
[Proof](LINEAR_PROFILE_SUPPORT_BOUND.md).

## A positive branch that must remain in the audit

An integral, locally factorable Hermitian covariance need not lift to a vector
of the original module. But the primitive cofactor case has a priced operation:
the prescribed-norm-generator algorithm decides Hermitian principality and can
reject the primary false covariance immediately. Ordinary principality alone
must not be substituted for this condition. Nonprimitive cofactors retain
bounded prime-allocation constraints; class relations do not by themselves
optimize their physical energy. The latest
[covariance audit](../dyadic-single-row/HERMITIAN_COVARIANCE_AUDIT.md) checks these distinctions.

The broader local relaxation minimizes over unitary twists of the original
module. Canonical filtration slopes do not distinguish those twists. A local
relaxation result therefore cannot silently become an optimizer in the supplied
class. Algorithms processing additional class information remain possible.

## A different operation to investigate

The peer proposed acquiring the scalar theta series through target-specific
modular relations. Every integral unimodular n-dimensional lattice has only
floor(n/8)+1 scalar theta coordinates of polynomial bit length. Supplied
coordinates price minimum-value extraction on all canonical unitary inputs,
including the classes excluded above. The proposal asks for an actual
bounded-cost relation compiler; none has been supplied.

The order-17 degree-32 example shows why class Fourier operations do not
automatically compute this compressed vector. Its five-dimensional scalar
theta space cannot carry a nontrivial rational C_17 translation quotient,
whose nontrivial irreducible has dimension sixteen. The compression kernel
is not translation-invariant. [Proposal and acquisition obligation](CLASS_AWARE_THETA_COORDINATES_PROPOSAL.md).

Even successful coordinate acquisition would need witness extraction and
coverage of arbitrary determinant and metric to meet the original target.
The remaining task is a priced global operation that keeps the physical
objective and actual input class together. None of the finite counts,
special-case algorithms or compressed descriptions is reported as completion.

## A priced operation emerged from the follow-up

The subsequent exchange acquired the proposed theta aggregate on a supplied
split-prime family. For U=P/bar(P), P=(p,X-r), the peer first wrote a Fourier
contraction with p^2 channels. The root then asked whether integral energy
could enforce membership in each nonzero fractional coset. Both proof agents
independently confirmed that it does. The integral coset remains exceptional
and retains its ideal-P syndrome check.
[Exact proof](EXACT_UNITARY_NEIGHBOR_THETA_AUDIT.md).

Centering a nonzero residue representative a gives nonnegative coordinate
costs p*u_j^2+2*a_j*u_j. A one-dimensional integer DP counts their sums; integer
total energy selects precisely the actual U vectors. Scalar rotation reduces
the residue menu to (p-1)/(2n) representatives. This is an explicit aggregation
algorithm with witness extraction. The earlier native modular-orbit identity
already contains its two-isotropic-line geometry; the new work is the centered
transfer, implementation and verification.

The [frozen implementation](unitary-neighbor-theta/README.md), taking only
n=32,p=193,r=94,B=4, returned the exact theta prefix

    [1, 0, 0, 1024, 73152],

certified minimum three, and the witness -1-X^3+X^17. Whole-process time was
0.137 seconds, with 110,225 DP transitions and three nonzero residue
representatives. No physical-vector enumeration was used at degree 32. All
five independent tiny physical-enumeration controls passed. A separate
[direct-syndrome replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-theta/independent_results.json) covered
all 193 cosets without orbit reduction or integer-energy filtering and matched
every coefficient. It also checked the witness in the archived rational basis.
The root's [arithmetic replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/neighbor_energy_identity_check.py) checked
12,000 nonzero-coset identities and twelve zero-coset exceptions.

The peer independently implemented a subsequent
[extension through energy 32](unitary-neighbor-dp/README.md). It returned the
same prefix and modular coordinates [1,-64,576,0,0], whose theta expression
matches all 33 computed coefficients. Through the proved modular expansion,
this also determines the full scalar theta series. That exploratory extension
took approximately 0.93 seconds, including checked integral and fractional
witnesses. It is separate from the predeclared energy-four experiment; neither
timing is a growing-degree benchmark.

A [separate review](unitary-neighbor-theta/PEER_EXTENSION_REVIEW.md) verified
all 33 coefficients using the Jacobi definition of Delta_8 and checked all
four witnesses. It corrected the work accounting without replacing the source
records: including witness-acquisition reruns, the longer computation scanned
5,581,052 transitions and made 4,519,812 positive count updates. Its recorded
elapsed time already included those reruns.

The general operation costs polynomially in n, numerical prime p, and cap B;
taking B=n suffices for this integral unimodular family. It gives a genuine
unconditional polynomial-time algorithm when the supplied prime is polynomially
bounded in n. It does not acquire such a chart for arbitrary classes or have
polynomial dependence on log p. Products with large residue index and arbitrary
metrics are not covered. This positive result and the descent obstructions are
both retained. The unrestricted research objective remains open.
