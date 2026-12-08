# A scoped selection bound for sparse Gaussian-linear products

Exact arithmetic and sharp norm gates do not imply uniform capture by
products of a polylogarithmic number of Gaussian-linear factors.
The existing large-minimum unitary ideal family gives a concrete
boundary for that portfolio, even with arbitrary multiplicities,
complete product-value normalization and small invariant isolation.
This does NOT cover sums, affine factors, nonlinear polynomial columns,
or non-Gaussian lower-field factors. No experiment is performed.

## Integral scalar forms on a canonical unitary ideal

Let E=Q(zeta_(2n)), h=n/2, and I be a fractional O_E-ideal with
I*bar(I)=O_E. Its canonical form is

    q0(x)=av_(E^+/Q)(x*bar(x)),  mu0=min_(0!=x in I) q0(x).

The canonical integer Gram is integral unimodular. Every nonzero
Q(i)-linear form is ell(x)=Tr_(E/Q(i))(beta*x). Let gamma generate
its full Gaussian image ideal ell(I), and replace ell by ell/gamma.
This individual normalization is exact and leaves the eventual
primitive product score unchanged.

The normalized form is integral on I. Since I is zeta-stable, the
trace-dual condition gives

    beta*I/gamma subset (1/h)*O_E,
    b=h*beta/gamma in I^(-1)=bar(I).              (1)

Here the relative different is (h), from the equation X^h-i.
Equivalently, pair with all powers of zeta to extract every relative
coefficient. The normalized form's squared Hermitian dual norm for
q0 is

    nu=h*sum_sigma |sigma(beta/gamma)|^2=q0(b)>=mu0.   (2)

Conjugation identifies the minima of I and I^(-1).

More generally let an isometry-preserving Hermitian metric q' satisfy

    alpha*q0 <= q' <= C*alpha*q0,

with alpha>0 and C>=1. Then every such normalized covector has dual
squared norm nu'>=mu0/(C*alpha). This follows from the reversed order
of dual quadratic forms. Hence the conclusion below is stable under
bounded-relative-condition metric perturbations; multiplying the
whole metric by a large integer does not change the relevant ratio.

## The sharp product lower bound and its actual fixed divisor

Take P distinct nonzero homogeneous Gaussian-linear forms ell_i,
each normalized to image Z[i], and positive integer weights s_i.
Put D=sum_i s_i and f=product_i ell_i^(s_i). Let d<=P be the complex
dimension of the span of their Hermitian dual vectors. On its complex
unit sphere, the marginal identity is

    E log|ell_i(X)|^2=log(nu_i')-H_(d-1),

where H_j=sum_(k=1)^j 1/k and H_0=0. It follows by integrating the
Beta(1,d-1) distribution of the squared first coordinate; d=1 is
immediate. The zero sets have measure zero and the logarithms are
integrable. A maximum is at least this logarithmic mean, giving

    max_(q'(x)<=B)|f(x)|^2
      >= [B*mu0/(C*alpha)]^D * exp(-D*H_(P-1)).   (3)

Now let J=<f(I)>_(Z[i]) be its COMPLETE Gaussian value ideal. At a
Gaussian prime of residue size q, each individually normalized linear
form is a surjective map from the local source to the local scalar
ring. Haar measure therefore gives E v(ell_i)=1/(q-1). Minimum is
at most mean, so

    v(J)<=D/(q-1).                               (4)

If q>=P, the P proper residue hyperplanes cannot cover their vector
space: they share zero and their union has at most
P*(q^(h-1)-1)+1<q^h points. Thus v(J)=0 at these primes.
These facts are the earlier weighted-factor fixed-divisor argument;
they allow arbitrary correlations and arbitrarily close factors.

There are at most two Gaussian prime ideals of each integer norm.
Without any prime-distribution estimate, (4) gives, for P>=2,

    log Norm(J)/D
       <= sum_(Gaussian p: Np<P) log(Np)/(Np-1)
       <= 2*log(P)*(1+log(P)).                   (5)

For P=1 the divisor is the unit ideal and the bound is zero. This
does not deny extra divisibility across different forms; it explicitly
allows and bounds the FULL extra divisor.

Combining (3)--(5), the exact normalized sharp score obeys

    rho_f >= [ B*mu0/(C*alpha)
                *exp(-H_(P-1)-2log(P)*(1+log(P))) ]^D.   (6)

All positive multiplicities and numerical degrees are allowed in this
mathematical inequality. Raising powers cannot repair a lower bound
already at least one. Scalar multiplication of f cancels between its
sharp norm and value ideal and does not evade (6).

## The complete single-orbit family has an even simpler bound

For factors from just one trace orbit, the simultaneous-attainer
theorem gives J=Z[i] after normalization, even with repetitions.
Their dual span has dimension at most h. Hence

    rho_f >= [B*mu0/(C*alpha)*exp(-H_(h-1))]^D.    (7)

Since exp(H_(h-1))<3h, B*mu0/(C*alpha)>=3h refuses EVERY nonempty
subset, repeated-factor product and power from EVERY covector orbit
at the Gaussian base. The edge oracle may use exact optimization;
this bound does not arise from an imperfect Fock estimate.

## An actual dyadic family and the exact scope

The antecedent [IDEAL_CLASS_MINIMUM](../../IDEAL_CLASS_MINIMUM.md)
proves that, for sufficiently large n, canonical unitary ideals
I=J/bar(J) of polynomial written height have mu0>=c*n for an absolute
c>0. The relevant proof was read and checked here, not inferred from
its title. Its ingredients are:

* at least n^(n/4)*exp(-O(n)) classes in the unitary image subgroup;
* at most [C0*(1+T/sqrt(n))]^(n/2) positive integral profiles of mean T;
* at most exp(O(n)) ideal divisors per profile when T<=n;
* integral representative ideals of norm exp(O(n))*n^(n/2), whose
  HNF bases, quotient ideals and canonical Grams have polynomial bits.

At T=c*n, sufficiently small absolute c makes the low-minimum classes
an exponentially small fraction. For I=J/bar(J), I*bar(I)=O_E gives
integrality and unimodularity of the canonical coefficient trace form.
These are recovered existing results, not a new ideal-class theorem.

Take caps B>=alpha*mu0/2, including the minimum cap and nearby
exclusion caps for large n. If C is fixed or polylogarithmic in n,
and P is polylogarithmic in n, the logarithmic loss in (6) is only
O((log log n)^2), whereas log(mu0^2/(2C)) grows as
2log(n)-O(log log n). Thus (6) eventually exceeds one, uniformly
over ALL choices of P normalized forms and all positive weights.
Small invariant isolation satisfying the displayed metric comparison
cannot repair this portfolio. No favorable basis is presumed.

This rules out a uniform successful selector for homogeneous products
of polylogarithmically many Gaussian-linear factors at the Gaussian
base under these whole-ball norm tests. It is NOT a complexity lower
bound for SVP, RANSAC or compact tensors. It does not cover polynomial
SUMS in a small acquired output space, affine/nonholomorphic factors,
conditioned domains, or non-Gaussian lower-field factors. A complete
small-output polynomial processor is a valid direction outside this
statement; its uniform acquisition theorem remains separate.

Derived symbolically by the peer. The parent completed independent
full-text review, including the trace-dual normalization, complex-sphere
logarithmic mean, local Haar valuation bound, finite-hyperplane cover
count, all-degree multiplicities and metric-comparison scope. The
parent also fully read and checked the antecedent ideal-family proof.
The experiment auditor has not yet reviewed this saved note.
No candidate arithmetic or historical producer/checker was run.
