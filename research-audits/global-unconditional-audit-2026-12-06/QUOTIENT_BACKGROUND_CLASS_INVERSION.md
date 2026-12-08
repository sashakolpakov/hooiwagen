# Class inversion relative to an acquired quotient histogram

This extends [sparse-variance class inversion](SPARSE_VARIANCE_CLASS_BOX_INVERSION.md).
It replaces the one constant background by the best integer background
on an explicit small quotient. It does not assume a successful quotient
exists for every input, and no experiment was run.

## Input-derived background and exact residual energy

Keep the odd group H, binary charges g_i, complete homogeneous list Delta,
fiber bound F=|Delta| and collision total C2 from the preceding theorem.
Give an explicit surjective homomorphism pi:H->Q in Smith coordinates,
with q=|Q| affordable, and put H0=ker pi, h0=|H0|=|H|/q.
The quotient may be supplied by an independently priced input rule;
it must not depend on an unknown target preimage.

The quotient DP starts at M^(0)_0=1 and uses

    M^(i)_c=M^(i-1)_c+M^(i-1)_(c-pi(g_i)).

It acquires all M_c=sum_(pi(h)=c) m(h) in O(r q) integer additions, with
O(r) bits per count. Independently choose an integer lambda_c nearest
M_c/h0, and set

    R(h)=lambda_(pi(h)),   E_R(h)=R(h)-m(h),
    S_R=C2-2 sum_c lambda_c M_c+h0 sum_c lambda_c^2.             (1)

Then S_R=sum_h E_R(h)^2 exactly. Completing the square separately in
each quotient class proves that this is the smallest squared residual
among ALL integer Q-periodic backgrounds. In particular S_R is no
larger than the earlier best-constant variance. Also 0<=lambda_c<=F.
All acquisition and the exact S_R budget test cost polynomial written
work in q,r,Delta and the group presentation. No full-H histogram is
constructed.

## Fourier oracle and signed exception acquisition

Use the same conjugate-character convention as the preceding theorem.
If chi is nontrivial on H0, R_hat(chi)=0. Otherwise choose one lift h_c
of each c in Q and compute

    R_hat(chi)=h0 sum_c lambda_c conjugate(chi(h_c)).             (2)

The result is independent of the chosen lifts. Kernel generators, lifts
and the test chi|H0=1 are computed by Smith/Hermite arithmetic. The
q-term sum in (2) is explicitly charged. Thus

    E_R_hat(chi)=R_hat(chi)-product_i(1+conjugate(chi(g_i)))

is acquired reversibly at polynomial cost in q and the written data.
Since E_R is integer-valued, support(E_R) and ||E_R||_1 are at most S_R.
For S_R>=1 the previous preparation with amplitude E_R_hat/(2S_R),
Fourier inversion, fixed support-sampling cap and Hadamard coefficient
estimates therefore acquires every signed integer exception in
poly(S_R,q) calls/work, with the same joint bounded-error guarantee.
The intermediate magnitude bounds remain O(F|H|); no numerical |H|
loop or extra precision assumption is introduced.

If S_R=0, the background is already exact and no sampling is needed.
For a proper quotient this cannot occur for a binary box in an odd
group: its Fourier product has no zero characters, whereas a function
constant on a nontrivial H0 has zero characters outside H0's annihilator.
The zero case is nevertheless handled directly by the formulas below.

## Exact deletion counts: a small quotient term plus exceptions

Let A_i=1+X^(g_i) on H and Abar_i=1+X^(pi(g_i)) on Q. Pullback commutes
with these operators and their inverses, since all group element orders
are odd. For k deleted digits J compute the rational Q-table

    rho_J=(product_(i in J) Abar_i^(-1)) lambda.

Each inverse is the alternating cycle sum divided by two. All cycles
can be processed directly on the q-element group; even the conservative
O(k q^2) arithmetic cost is affordable. Bit sizes grow by only polynomial
amounts in k,r,log q. A zero quotient charge simply divides the table by
two. This calculation does not enumerate cycles in H.

With W_J the signed k-variable class count in the preceding theorem,

    f_(-J)(t)=rho_J(pi(t))
              -2^(-k) sum_(h in support E_R) E_R(h) W_J(t-h).   (3)

The first term follows from pullback; the second uses the same full-H
reciprocal formula. Although the terms can be rational or negative,
their combination is the exact nonnegative integer completion count.
W_J is computed by the already priced parity split, Smith affine lattice
and k-dimensional Barvinok count. Thus the original group equation is
preserved in every exception contribution.

The preceding minority-pin algorithm now applies without change. A
fiber has at most F members; choose smaller positive branches until
one remains, using at most floor(log_2 F) actual pins. Forced coordinates
need not be pinned. Final bit readout uses one additional deleted digit.
All returned tuples are checked in the original class equation.

Beyond the presentation and Delta acquisition, a conservative cost is

    poly(r,F,q,S_R,log(1/epsilon)) * ell^O(k_* log(k_*+1)),
    k_*=floor(log_2 F)+1,

where ell is the written size of the affine-lattice counting instances.
It is quasipolynomial under the displayed numerical/bit budgets. For
ordinary dyadic class instances the existing specified-prime theorem
supplies ell=poly(k_*,n,log(2K)) independently of original height beta;
the reduced-kernel argument is recorded in the
[class-interface lemma](DYADIC_CLASS_COUNTING_BIT_INTERFACE.md). Thus
this stage costs QP(n)*poly(beta) in the stated small-deviation regime,
with prior acquisition charged. Arbitrary group presentations retain the
explicit-data caveat. Negative answers retain bounded quantum error.

## A strict parameter improvement, with its scope

Take d>=2, L=2^d+1, H=Z/L times Z/3. Use d binary radix charges
(1,0),(2,0),...,(2^(d-1),0) and one charge (0,1).
The box is injective and its image is

    {0,...,L-2} times {0,1}.

Its best constant is one, with variance L+2. Projection to Z/3 has
quotient counts L-1,L-1,0, so its acquired background is 1,1,0 and
S_R=2. Thus quotient conditioning can reduce an exponentially large
constant variance to two with a three-element quotient. This is an
algebraic example, not a run. Its radix relations also mean it does not
demonstrate difficult dyadic-lattice coverage beyond the earlier height
argument.

## Antecedents and the missing quotient-selection theorem

Periodic backgrounds with sparse exceptions and their physical readout
already appear in [ABELIAN_SEPARATOR_RECOVERY](../../ABELIAN_SEPARATOR_RECOVERY.md)
and [AFFINE_SEPARATOR_RECOVERY](../../AFFINE_SEPARATOR_RECOVERY.md).
Those methods can even acquire a hidden period when the table is
available as an affordable signed coset sum with slice-square prices.
The full class-box histogram is not automatically supplied in that form.

Here the additional access mechanism is the complete-Delta collision
total, the small-quotient DP, and the Fourier exception preparation.
It needs one root background and then exact few-pin reciprocal counts,
rather than assuming every internal table or every long physical prefix
already has an affordable representation. The reciprocal and minority
operations themselves retain their cited prior-art attribution.

Any explicitly priced quasipolynomial menu of quotients can be tried,
testing S_R before acquisition and charging all failures. The trivial
quotient is included, so the earlier constant test remains available.
Enumerating ALL small-index subgroups is not asserted quasipolynomial
in growing group rank, nor do the older hidden-period algorithms apply
without their slice access assumptions. A successful small quotient
with small S_R has not been proved to exist for every first-minimum
allocation box. This extension strengthens the acquired background
family; it does not settle that uniform selection/coverage question.

Independent proof-auditor review checked the complete note: per-coset
rounding, the Fourier factor h0, reciprocal pullback, zero-residual
case, strict parameter example and minority-pin cost all passed. No
numerical control or quantum preparation was executed.

The root independently checked the quotient DP, residual minimization, Fourier oracle, rational deletion counts and strict product-group example. No implementation was executed.
