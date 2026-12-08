# Normalize the input and use polynomial rigidity before full capture

The [preceding continuation](POLYNOMIAL_RELATION_ACQUISITION_CONTINUATION.md)
acquired relations from one native input, proved exact failures of three
fixed banks, and gave common-divisor readout. This continuation challenges
both sides of that result: the coordinate-dependent bank and the amount of
algebraic information needed for readout. The global unconditional exact-SVP
goal remains unproved.

## The transported bank failure is repairable on the exhibited family

The old no-certificate floor is a theorem about its fixed polynomial image,
not the underlying lattice. [Metric normalization](GRAM_LLL_ORBIT_CHART_NORMALIZATION.md)
prices ordinary exact LLL, conjugation of the scalar action and construction
of a fresh orbit chart. Its metric and chart-height bounds depend on the
intrinsic last successive minimum and on the original written data. It does
not produce a canonical chart or remove arbitrary intrinsic anisotropy.

The existing largest-admissible-pivot prefix has an additional use. After
LLL, retain the prefix ending at the last Gram--Schmidt squared length at
most the energy cap B. Every affordable vector lies in it, and every
retained basis vector has energy at most 2^(d-1) B. Its original coordinates
therefore have a fixed polynomial bit bound. Taking the scalar-invariant
core and recomputing its saturated lattice from these bounded original
vectors prevents repeated intermediate height amplification. This is a
refinement of the existing original-chart refresh, with antecedents cited.
Finite-index and affine restrictions cannot be discarded by this operation.

For the actual transported anisotropic control, every vector outside its
short E-line has energy at least 2^64, while the dimension-eight LLL factor
at cap one is 128. The existing LLL prefix/core mechanism therefore recovers
that line under every integral unimodular presentation. This is a proved
repair for the exhibited gap; isolation does not create the same gap on
arbitrary inputs.

## Distinguish pure powers, integer divisions and mixed tensors

The [power/divisibility audit](RELATIVE_NORM_POWERS_AND_DIVISIBILITY.md)
checks an exact identity: for pure powers of the same relative norm,

    Gamma_(s),ab = Gamma_(1),ab^s,

entrywise. Reacquisition supplies no additional contraction gain on those
particular columns. This does not freeze their integer-valued polynomial
lattice. Generic multinomial content gives proved coefficient divisors,
acquired by a polynomial-size gcd recurrence. Known divisors of the base
coefficients must be included before making a comparison.

In the dyadic extension E/Q(i) of degree m, the existing trace mechanism
gives the especially cheap normalization

    sm/gcd(sm,j) divides [Z^j] A(Z)^s.

It follows from A' in m Z[i][Z] and (A^s)'=s A^(s-1) A'. This includes
odd prime factors from s. At degree one in Z the base divisor m was already
available; comparing only with an unnormalized bank would overstate a new
tensor gain.

Mixed products behave differently. [The mixed-product theorem](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md)
contracts different local factors before their global norm. For two
orthogonal coordinate factors in the free metric, the resulting squared
norm of A_0*A_m is 2^(-m), whereas either endpoint norm alone has norm one.
At cap one this certifies the union of the two coordinate E-lines.
The local identity

    (|z1|^2+|z2|^2)^2-4|z1*z2|^2=(|z1|^2-|z2|^2)^2

and tensoring give the stronger bound 4^(-m). General covector pairings
also have a priced pointwise correction. These are explicit gains from
mixed tensoring and stronger references; none proves uniform bank capture.

The [local optimization extension](LOCAL_PRODUCT_OPTIMIZATION.md) handles any
written product of k forms. Each embedding uses only 2R real variables,
with cost (k+1)^O(R) times polynomial field/bit factors. Separate upper
intervals and the well-conditioned cosine basis acquire one positive t in
F; its rational norm is within (1+epsilon)^m of the optimal global
pointwise coefficient. Exact local quantifier elimination validates it.
Constant loss uses epsilon of order 1/m. This supplies neither a free
precision bound for an unknown tiny margin nor an all-combination Gram.

## Acquire the full integer-valued polynomial lattice when affordable

The [physical evaluation construction](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
strengthens primitive column normalization. For homogeneous quadratics,
values at e_i and e_i+e_j recover monomial coefficients by a unimodular
integer transformation. Intersecting their rational evaluation space with
Gaussian integer vectors gives the FULL integer-valued lattice in the
written polynomial span, using O(d^2) evaluations, exact lifts and Gram
transport. This retains joint divisions missed by normalizing each column.

For degree at most t, the integer simplex and Newton differences give the
complete analogous construction at cost polynomial in binomial(d+t,t).
That count is quasipolynomial for polylogarithmic t and polynomial d, but
can be exponential when t is comparable with d. Trace and content divisors
remain useful when the simplex is too large. The saturation is justified
in physical evaluation coordinates, not arbitrary grid coordinates.

## A few quadratic equations can already suffice

The [few-quadratic readout theorem](FEW_QUADRATIC_RELATION_READOUT.md)
parameterizes rank one as b*b^* before solving the acquired equations.
In each complex-projective chart, k acquired Hermitian or holomorphic
relations give k real quadratic equations in 2(r-1) variables, after
counting both parts of a complex zero equation. A proved quadratic-map
sampling algorithm is polynomial in r for fixed k.

Sampling alone does not certify a finite locus. The new derivation uses
each sample's coordinate polynomial H_a and tests whether another solution
can satisfy t*H_a(x_a)=1. This remains a quadratic-map problem with only
k+2 map components. All such tests are empty exactly when the locus is
finite. Thus empty/finite/infinite classification and complete finite-ray
readout cost r^O((k+1)^2) times a polynomial in coefficient bits.

This removes the earlier requirement that the surviving matrix space
have only polylogarithmically many dimensions. Three equations can isolate
two physical norm rays while that space has dimension r^2-3. The theorem
prices the actual real geometry; it does not confuse a complex curve with
an infinite real locus. The general sampler is not implemented in this
continuation.

## Positive relations yield linear coefficient equations

A [positive combination of acquired quadratic relations](POSITIVE_RELATION_COEFFICIENT_DESCENT.md)
gives C>=0 and b^*C b=0, hence C b=0. This can acquire many linear
relative-norm coefficient equations at once, without separately proving
each row small in its dual Gram.

Within a written k-dimensional matrix span, exact positivity is tested
using the characteristic coefficients of C and trace(C)=1. Small-parameter
real algebraic sampling acquires such a combination if it exists. Its
coefficients may be algebraic; a shared real number field and coefficient
descent give Gaussian-rational equations valid for every physical b.
One application, or maximum-rank acquisition within that fixed span, has
an explicit (r+1)^O(k+1) structural cost. Unrestricted iterative facial
reduction is not assigned an unproved height bound.

## Input-only normalization experiment

The [normalized-input experiment](normalized-norm-relation-acquisition/README.md)
tests ordinary metric LLL followed by the old absolute bank and a new
half-degree Gaussian coefficient bank. It reuses the four old inputs as
data, with no old optimizer rerun or unnormalized retry. All normalization,
kernel, lattice reduction, gcd and line-transport costs are charged.
The single sealed execution passed in 42.911 seconds, including independent
checking. All four workers completed and all three corruptions were rejected.

| Input | Absolute relations, each reference | Gaussian relation rank | Gaussian readout |
| --- | ---: | ---: | --- |
| Native anisotropy | 8 | 2 | One E-line |
| Dense transport of the same lattice | 8 | 2 | One E-line |
| Dense graph, cap 5 below minimum 6 | 0 | 0 | Decline |
| Isotropic metric, cap 4 | 0 | 0 | Decline |

Each one-line cover contains all eight nonzero through-cap words in original
coordinates. Exact full-bank Gram--Schmidt floors rule out every strict-test
integer combination in the declined banks: the graph's cap-scaled floors
are 625/64 (absolute balanced) and 125/92 (relative); the isotropic floors
are 256 and 8. These conclusions concern those fixed images and references.

The prototype uses primitive per-column Gaussian normalization. It does
not execute joint saturation, mixed-product optimization, zero-lock
conditioning, the invariant-core refinement or child SVP. Successful
relative readouts used constants-only annihilators and infinity; generic
nonconstant-gcd/root readout was not exercised. The other new results are
reviewed mathematics, not execution claims. No quantum routine was run.

## Remaining global statement

The allowed readouts are now more explicit and less restrictive: common
divisors, a small surviving matrix space, a small set of quadratic equations,
or a positive relation exposing linear coefficient constraints. Input-derived
normalization and proved integer divisions can change which equations the
compact tensor computation acquires. A global proof must still bound the
total cost of selecting and using these operations so that every required
threshold yields a word, an exclusion, or a completely charged useful
cover. None of the fixed-bank failures or pure-power identities is a lower
bound against that broader construction.
