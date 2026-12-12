# Sparse polynomial norm coefficients: one further certified division

The new [two-layer theorem](TWO_LAYER_POLYNOMIAL_NORM_JETS.md) addresses
the next operation left by the [preceding checkpoint](SPARSE_NORM_JETS_AND_EXACT_READOUT_CONTINUATION.md).
For this norm-coefficient bank, a newly discovered congruence can now be
divided once by rho=1-i and its residue acquired exactly with a uniform
quasipolynomial cost. Repeated strengthening and uniform successful-certificate
coverage remain open. The global goal is incomplete.

The [higher-precision successor](HIGH_PRECISION_AND_GLOBAL_JET_CONTINUATION.md)
now supplies a filtered algorithm beyond rho^2 and a separate complete
all-precision/global operation for low-index coordinate-jet banks. The
two-layer result and its original scope below remain as the earlier step.

## Tensor representation and support

The [arbitrary-parameter construction](ARBITRARY_PARAMETER_NORM_JET_DRAFT.md)
allows F_i(T)=sum_l x_(i,l)(z)T^l, with integral affine B-linear
coefficients on one common rank-R input. Give binary weights s_i and
normalize a coefficient B_h of product_i N(F_i(T))^s_i by

    d_h=eg/gcd(eg,h),  g=gcd_i(s_i).

The trace derivative proves this division coefficient-integral. Use its
derivative coefficient when v_2(h)<=v_2(eg), and its raw coefficient
otherwise; h=0 is raw. Both branches require only characteristic-two
arithmetic. Binary carries have width bounded by the sum of numerical
parameter degrees, which are charged even for sparse exponents.

At precision rho^2, the same rule works over A/(2). The multiplication
adjugate is F_i^(e-1) modulo 2B, and the integral map tau=Tr/e preserves
that congruence. Norm coefficients reduce through the ring isomorphism
B/pi^2 -> A/rho^2. The carry computation applies Frobenius to its
COEFFICIENTS as well as its parameter exponents.

The trace term has Boolean degree at most log_2(e)+1. Other functions
share the same 2R low input bits. Products of at most v normalized
coefficients have degree on the 2eR physical input bits at most

    d_2=2R+v(log_2(e)+1).

The combined low-digit rank may replace 2R. Evaluate only inputs of
support at most d_2: their rows generate the ENTIRE joint value module
modulo rho^2. Cost is P(1+2eR)^O(d_2) times polynomial evaluation work,
with fixed polynomial dependence on binary weights. For polylogarithmic
R,v and quasipolynomial numerical parameter degrees and bank size, this
is a quasipolynomial operation.

Every nonzero additive scalar test of the bank has nonzero mass at
least 2^(-d_2). Thus O(2^d_2(P+log(1/epsilon))) uniform physical samples
span the complete value-row space with error at most epsilon. Exact
low-support evaluation independently certifies congruences. This proves
sampling mass without assuming a favorable tensor index.

## The new division and its limit

Suppose H is an integral linear combination of bank columns and the
first-layer module proves H=0 modulo rho on every word. Its Boolean
coefficients modulo rho^2 are divisible by rho, since each is a finite
difference of such values. Therefore (H/rho) modulo rho has the same
degree bound on the enlarged 2eR-bit cube. One NEW joint division is
acquired exactly. Products of new residues have the sum of their degree
bounds, with every factor charged.

The larger cube is necessary. The allowed columns Y=tau(z) and Y^2
give Q=(Y^2-Y)/rho. Inputs 0 and rho agree modulo rho B but give
different Q residues. First-layer data alone cannot recover Q; the
two-layer operation supplies the missing information.

A second new division of the ORIGINAL bank can require rho^3 precision.
That ring has characteristic four, so the linear Frobenius argument no
longer applies unchanged. The next local task is controlling representation,
support and evaluation cost through enough new divisions. The next layer
is neither ruled out nor covered by automatically iterating this theorem.

## Socratic checks

**Peer:** Polynomial dependence on T preserves the trace support bound,
but endpoint division initially appears to need higher precision.

**Root and auditor:** The valuation split leaves an odd multiplier.
Compute the derivative or raw coefficient over the residue ring. Carry
width depends on numerical parameter degree, not expanded multiplicity.

**Root:** Can two retained layers actually process a newly found congruence?

**Auditor:** Yes. The adjugate congruence must lie in the multiplication
algebra before tau is applied. Frobenius must act on the dual-number
coefficients, and the input cube grows from eR to 2eR bits.

**Root and auditor:** Every Boolean coefficient of the vanishing combination
is divisible by rho. Divide once without increasing degree. Another new
division requires more precision.

The [independent audit](TWO_LAYER_POLYNOMIAL_NORM_JET_AUDIT.md) checks
these points. Root read the complete arbitrary-parameter draft and audit;
both agents full-read the saved two-layer theorem and passed it. No solver,
historical checker or new numerical experiment was run for these proofs.

## Practical evidence and global obligation

The [eight-case portfolio](EIGHT_CASE_PORTFOLIO.md) is explicitly bound
to the original inputs, with exact minima 6,2,6,44,2,3,3,3. The final
case's independent exhaustive check covered 790,092 nodes; its outer
search/check wrapper took 35.231071833 seconds. The separate portfolio
audit checks 141 frozen hash entries and ten original-Gram witnesses.
It combines recorded certificates rather than executing a new portfolio.
Earlier UNKNOWN outcomes and their costs remain preserved.

The GLOBAL obligation is stronger than this local normalization. For
every marked input (G,J) and relevant cap, bound the entire input-derived
search for banks, tensor products and new divisions until certified
equations exclude that cap or force an already priced locus containing
the required minimum. Degree, support, strengthening rounds, failed
proposals and original-coordinate readout must together fit
QP(conductor)*poly(original bits). Isolation and polynomial rigidity
do not by themselves provide that bound. Neither the local theorem nor
the finite portfolio proves it; no quantum algorithm was run.

The final [document and report-binding check](../../../code/research-audits/global-unconditional-audit-2026-12-06/norm_jet_two_layer_document_check.json)
passed for nine documents, 205 local links and the saved portfolio report.
Its [initial link-parser failure](../../../code/research-audits/global-unconditional-audit-2026-12-06/norm_jet_two_layer_document_check_initial_failure.json)
is preserved: the new checker initially mistook indented mathematical
notation for a link. Only that new document check was corrected and
rerun. No historical check or frozen computation was repeated. Document
hashes in the report precede this final report-link paragraph.
