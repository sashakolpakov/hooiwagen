# Acquiring the physical coefficient module by extension evaluation

A written polynomial circuit bank admits randomized acquisition of its
entire dyadic COEFFICIENT module without monomial expansion. Evaluations
in a small unramified extension and extraction of base-ring components
recover coefficients, not the physical integer-value module.

The result is Monte Carlo. Every returned module is a submodule of the
true coefficient module; equality has a stated failure probability.
Taking its dual can produce invalid divisions on failure. No deterministic
certificate or Las Vegas normalization is claimed.

## Input and a known finite-index bound

Let A=Z_2[i], rho=1-i. Give h polynomials P=(P_1,...,P_h) in
A[X_1,...,X_d], represented by polynomial arithmetic circuits, of total
degree at most D. Known scalar divisions may be cleared; no division by
a variable expression is assumed. Let C be the A-module of their joint
coefficient rows. Suppose an acquired integer b>=0 certifies

    rho^b A^h subset C subset A^h.                       (1)

For the previously normalized cyclotomic banks, the ideal-weighted
coefficient construction provides this promise with
b=v_rho((2e)^D) in the all-embedding case. Its preprocessing, rational
coordinate changes and exact dependency quotient remain charged; see
[GLOBAL_ODD_NORM_VALUE_SATURATION](GLOBAL_ODD_NORM_VALUE_SATURATION.md)
and [ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md).

The degree-zero case is direct. Otherwise choose f with Q=2^f>=2D,
and an unramified extension A'/A with residue field F_Q. Fix an integral
A-basis and any fixed lifts of residue elements. Polynomial-basis lifts
with coefficients zero and one suffice; Teichmuller lifts are unnecessary.
For error allowance 0<delta<1, use

    m=h+ceil(log_2(1/delta))                             (2)

independent samples, assigning every physical variable independently and
uniformly in F_Q and evaluating at its chosen lift.

## Construction and deterministic inclusion

Evaluate each sampled row P(x) modulo rho^(b+1) in A'. Extract all of
its component rows in the fixed A-basis. Lift them arbitrarily to integral
Gaussian rows and adjoin rho^(b+1)A^h; compute the resulting module S by
exact normal forms. Always

    rho^(b+1)A^h subset S subset C.                     (3)

An exact extension evaluation is an A'-linear combination of coefficient
rows. Its A-components therefore belong to C. Finite-precision lifts
change these rows by rho^(b+1)A^h, contained in C by (1). Thus S remains
full rank and a genuine submodule even on the failure event.

## Equality with high probability

For the proof only, choose a row basis B of the unknown C and put
Q(X)=P(X)B^(-1). Its coefficient rows are integral and generate A^h.
For each nonzero lambda in F_2^h, Q(X)lambda modulo rho is a NONZERO
polynomial of degree at most D. The polynomial zero bound gives
probability at most D/Q that it vanishes at a uniform point of F_Q^d.

If the extracted component rows fail to span C/rho C, some nonzero
lambda annihilates all of them. This is equivalent to vanishing of all
m extension evaluations of Q(X)lambda. Hence

    Pr[S+rho C != C] <= (2^h-1)(D/Q)^m
                      <= 2^(h-m) <= delta.             (4)

The filler rho^(b+1)A^h is contained in rho C and does not affect this
residue-span event. On success S+rho C=C; the finite module C/S is then
zero by Nakayama's lemma. Thus S=C with probability at least 1-delta.

The hidden basis is only a proof device, not an acquisition oracle.
The bound does not involve the number of monomials or require sampling
a favorable unknown coefficient. Precision b+1 suffices because its
approximation errors already lie in rho C.

## Circuits, formal conjugation and height

The variables are the ordinary INTEGER coordinates of the lattice.
For a nonholomorphic bank, conjugation means conjugating the WRITTEN
COEFFICIENTS while fixing these formal variables. Conjugating sampled
auxiliary extension variables would evaluate a different function and
invalidate the proof.

Norm/determinant circuits can be evaluated after base change to A'.
A division-free determinant algorithm avoids variable denominators.
Known scalar denominators are handled by evaluating cleared numerators
at the additional known precision, then dividing exactly. They affect
arithmetic precision, not f, m or a structural exponent. Integrality
and (1) are prior hypotheses; the samples do not certify them.

Choose the least f with 2^f>=2D. Then Q=2^f<4D. Enumerate the at most Q
monic binary polynomials of degree f and apply the exact Frobenius
irreducibility test until one succeeds. Such an irreducible polynomial
always exists, so setup is deterministic and polynomial in numerical D.
A monic lift gives the unramified algebra. Each sample uses d field elements and one
circuit-bank evaluation, followed by f component rows. Normal forms have
finite precision b+1, with any known denominator shift included.

The cost is polynomial in circuit size, d,h,D,b, original coefficient
heights and log(1/delta), with f=O(log(D+1)). For the declared sparse
norm banks this is QP(n)*poly(original bits,log(1/delta)). No physical
monomial array of size binomial(d+D,D) is expanded.

## Global coefficient normalization without factorization

Write A_0=Z[i]. After C' normalization, the true GLOBAL coefficient
module satisfies rho^b A_0^h subset C_0 subset A_0^h: (2e)^D is a
Gaussian unit times a power of rho. All odd localizations are full.

Use a monic polynomial with zero/one coefficients lifting the irreducible
residue polynomial. Its quotient algebra over A_0 is free with the
displayed polynomial basis. It need not be a globally unramified number
field; its dyadic completion is the required extension. Integral residue
lifts and component extraction give GLOBAL A_0-linear combinations of
coefficient rows. Finite-precision representatives differ by
rho^(b+1)A_0^h, still inside C_0. Thus Gaussian HNF returns S_0 subset C_0.

The local proof gives equality at rho with probability at least 1-delta.
At every odd prime, the adjoined rho^(b+1)A_0^h already localizes to the
full standard module. Therefore S_0=C_0 globally on the same success
event. This acquires the complete physical coefficient module, including
its dyadic discrepancy, without factoring a sampled determinant or large
input ideal norm. Exact characteristic-zero extension evaluations are
used only to prove inclusion; the algorithm needs finite precision alone.

## What is, and is not, certified

Inclusion (3) is deterministic; equality is probabilistic. If S is too
small, its dual S^* is too large and can contain invalid coefficient
divisions. A downstream bounded-error algorithm must include delta in
its error budget. An exact proof artifact needs a separate exact argument
C subset S. Independent randomized polynomial tests can reduce error,
but do not make the sampling record a deterministic or Las Vegas proof.

Extension evaluation intentionally separates coefficients that physical
integer evaluations may fail to distinguish. It does not acquire their
value module or its additional fixed-divisor corrections. The recorded
norm-power examples retain a substantial value defect AFTER full physical
coefficient saturation. General ramified value saturation and useful-bank
coverage therefore remain separate requirements.

The parent derived the construction, fixed-annihilator union bound and
global corollary. The proof auditor independently checked component
descent, finite-precision inclusion, the hidden-basis/Nakayama argument,
formal conjugation, and probability/height accounting. No numerical
experiment or frozen artifact is changed.

The root independently read the complete proof and checked every inclusion,
the global corollary, and the bounded-error caveat. The deterministic
finite-field setup above leaves delta as the sole sampling failure allowance.
