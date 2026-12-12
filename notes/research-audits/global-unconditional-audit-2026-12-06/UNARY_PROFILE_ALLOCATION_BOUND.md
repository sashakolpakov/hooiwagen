# Pricing rank-one realization after sparse profile acquisition

This is a refreshed audit of the procedure and subexponential bound already
in [CORRELATION_ROUTE](../../CORRELATION_ROUTE.md), including its optional
Grover improvement. It is not a new algorithm or coverage theorem.
The stronger existing [Fourier list](../../FOURIER_SQUARE_RECOVERY.md)
already acquires every bounded-energy profile in 2^O(K^2 log^2(2n)) time.

The [Fourier sparsity theorem](COHEN_SPARSE_POSITIVE_PROFILES.md) prices a
complete bank of positive integral profiles at bounded energy. In rank one,
the remaining task has an explicit finite ideal-allocation formulation.
Combining the two gives a subexponential quantum cutoff algorithm for each
fixed energy cap. The bound is not quasipolynomial in the conductor degree.
This is a mathematical algorithm, not a benchmarked implementation.

## Exact realization by ideal allocations

Write the acquired unary module as a fractional R-ideal I with metric
q(x)=av(h*x*bar(x)), where h in E^+ is totally positive. The normalized
trace pairing makes the power basis of R self-dual. Integrality of the
marked lattice therefore implies

    A = h I bar(I) is an integral R-ideal.                 (1)

Indeed integrality of every av(h*x*bar(y)*z), x,y in I and z in R, forces
each h*x*bar(y) into R. The chart, ideal arithmetic and h have polynomial
written size in the original G,J input.

For a candidate positive integral profile alpha, form the fractional ideal

    T = (alpha) A^(-1).                                  (2)

If T is not integral, the profile is impossible. Otherwise a vector v in I
with h*v*bar(v)=alpha determines the integral ideal J=(v)I^(-1), satisfying

    J bar(J)=T.                                         (3)

Conversely, for every integral ideal J satisfying (3), the fractional ideal
B=IJ has

    B bar(B)=(alpha/h)R.

The deterministic polynomial-time prescribed-generator algorithm decides
whether B has a generator v with v*bar(v)=alpha/h, and constructs one if
it exists. Such v belongs to I because J is integral. This is precisely
the norm-compatible hypothesis of [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373),
not a substitution of a general principal-ideal oracle. Thus the finite
procedure is complete and includes nonprincipal I.

Factor T into prime ideals. At a prime fixed by complex conjugation,
its exponent in T must be even, and its exponent in J is forced to be
half. At a conjugate pair p,bar(p), both exponents in T equal some t;
the exponents in J are e,t-e for any e in {0,...,t}. Every allocation
is examined and its prescribed-generator decision is charged. The number
of allocations is exactly

    product_(split conjugate pairs p,bar(p)) (t_p+1).      (4)

This formula displays the arithmetic search left after a field profile
has been recovered. It is an upper-bound algorithm, not a lower bound
against more efficient tensor or class-group methods.

## A conductor-dependent bound

Let K>=1 be an integer and suppose av(alpha)<=K. Absolute ideal norms and AM--GM give

    Norm(T)=Norm_E(alpha)/Norm(A) <= K^n.                 (5)

The prime over two is fixed by conjugation and causes no choice. Every
odd prime ideal of R has residue cardinality q congruent to one modulo
2n, hence q>=2n+1: reduction of zeta has order exactly 2n in that residue
field. A split pair of exponent t contributes q^(2t) to Norm(T). Hence

    sum_p t_p <= n log K / (2 log(2n+1)),
    product_p(t_p+1) <= 2^(n log K/(2 log(2n+1))).         (6)

Quantum integer factoring followed by finite-field polynomial factoring
and exact ideal arithmetic obtains the prime ideal factorization in
polynomial written cost, with the usual bounded-error amplification.
All subsequent prescribed-generator calls are deterministic polynomial
time. This factoring step and amplification are part of the claimed
quantum cost; they were not executed in the practical panels.

With s(K)=exp(O(K^4 log^8(2K))), combining (6) with the complete sparse
profile bank gives the cutoff decision-and-search cost

    K (nK)^{O(min(n,s(K)))}
      * exp(O(n log K / log(n+1))) * poly(input bits).    (7)

Using the stronger Fourier list replaces the first factor by
2^O(K^2 log^2(2n)). For each fixed K the overall bound remains
exp(O_K(n/log n)) poly(input bits). It returns
a shortest vector of energy at most K or certifies that there is none.
For arbitrary K the displayed cost is retained; it is not hidden inside
the polynomial input factor. The large constants in the sparsity bound
are not calibrated for a numerical implementation.

At energy at most two the explicit profile list is much stronger: all
listed profiles have only dyadic prime support. Any integral T dividing
(alpha) has the same property, so (4) has at most one allocation. This
recovers the absence of an odd-prime orientation search at that cutoff.
It does not assert the same property at energy three.

## What remains for the requested quasipolynomial result

Even at a fixed larger cap, (6) allows exp(O(n/log n)) allocations. No
argument here compresses their prescribed-generator tests into a
quasipolynomial computation. At general caps, the available sparse-bank
bound also exceeds that budget. A uniform improvement must address these
parameters, or prove an alternative realization/exclusion method that
avoids enumerating them. The existence of rigid polynomial equations
and the ability to represent their tensor powers are retained; neither
has been charged as a solution to these allocation choices.

The Socratic peer independently checked (1)--(6) and the exact
Lenstra--Silverberg hypothesis. No archived class label, minimum or
principal-ideal answer is used in this argument.

Before raw allocations, retain the existing
[bounded-profile descent](../../BOUNDED_PROFILE_DESCENT.md),
[moving-prime descent](../../DYADIC_NORM_SUPPORT.md) and
[Galois-class measurements](../../SHORT_GALOIS_CLASS_RELATIONS.md).
These solve some inputs without enumerating the displayed box. Its size is
not a hardness claim or a lower bound for the full portfolio. At polylogarithmic
energy, complete profile acquisition is already priced; uniform nonfree
phase/ideal realization is the remaining obligation for this route.
