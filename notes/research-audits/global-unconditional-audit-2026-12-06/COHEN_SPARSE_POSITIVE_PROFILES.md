# Sparse positive profiles from Fourier rigidity

This recovers an existing repository result: see
[CORRELATION_ROUTE](../../CORRELATION_ROUTE.md) and the sharper Sanders bound in
[SHORT_GALOIS_CLASS_RELATIONS](../../SHORT_GALOIS_CLASS_RELATIONS.md).
The exact moment encoding below connects it to the current processor; no
novelty is claimed for Prony reconstruction. For complete profile acquisition,
the existing [Fourier list](../../FOURIER_SQUARE_RECOVERY.md) is stronger:
it costs 2^O(K^2 log^2(2n)) at all ring ranks, including dense profiles.
Polynomial coefficient sparsity is not required for that list.

There is an unconditional conductor-independent sparsity bound for positive
integral profiles in the dyadic tower. It does not require a profile to be
an integral Hermitian square or a sum of such squares. Its dependence on
energy is large; it is not a general quasipolynomial SVP theorem.

## The coefficient bound

Let n be a power of two, E=Q(zeta), zeta=zeta_(2n), and R=Z[zeta]. Write

    alpha=sum_(j=0)^(n-1) a_j zeta^j,  a_j in Z.

Assume alpha is totally positive and av(alpha)=Tr_(E/Q)(alpha)/n=K.
Then, for an absolute constant C,

    2 sum_j |a_j| <= exp(C K^4 log^8(2K)).                 (1)

In particular the number of nonzero coefficients is bounded independently
of n for each fixed K. The constant is not calibrated here for practical
enumeration.

Use the finite additive group A=Z/(2n). Define the integer-valued function
f(j)=a_j and f(j+n)=-a_j for 0<=j<n. With normalized Fourier transform,

    fhat(r)=0                         if r is even,
    fhat(r)=alpha(zeta^(-r))/n         if r is odd.         (2)

All odd powers are primitive because n is dyadic. Consequently all the
nonzero Fourier coefficients in (2) are positive real numbers and

    ||f||_A=sum_r |fhat(r)|=av(alpha)=K.                   (3)

Sanders' quantitative integer-valued form of Cohen's theorem supplies
an integer-weighted sum of subgroup-coset indicators for f, with total
absolute weight at most exp(O(K^4 log^8(2K))). This is Theorem 1.1, with
the displayed quantitative dependence from Theorem 10.1 at delta=1, in
[Bounds in Cohen's Idempotent Theorem](https://arxiv.org/pdf/1610.07092),
pp. 2 and 43. No algorithm for finding that decomposition is needed below.

Apply the linear projection P=(I-tau_n)/2, where tau_n translates by n.
We have Pf=f. Every nontrivial subgroup of the cyclic group A contains its
unique element of order two, namely n. Each of its cosets is therefore
tau_n-invariant and is killed by P. Only singleton cosets survive, and

    P 1_{j}=(1_{j}-1_{j+n})/2

has unnormalized coefficient l1 norm one. The triangle inequality gives

    2 sum_j |a_j| = sum_(j in A) |f(j)|
                  <= sum_W |z(W)|,

proving (1). This projection step is the reason large subgroup supports
cannot invalidate the bound in the power-of-two setting.

More generally the same argument bounds the power-basis coefficient l1
norm of ANY integral alpha in terms of the average absolute value of its
conjugates. Positivity identifies that average with the energy K here.

## A complete sparse bank at all module ranks

For any integral positive marked module (G,J), a nonzero integral vector
x has the totally positive integral profile

    h(x,x)=q(x)+sum_(j=1)^(m-1) Q_j(x) S_j,
    m=n/2, S_j=zeta^j+zeta^(-j), Q_j(x)=x^T G J^j x.

Thus (1) applies independently of ring rank, ideal class or metric. If
q(x)<=K and s is the lesser of m-1 and the ceiling of the right side of
(1), at most s of the Q_j are nonzero. The deliberately loose ceiling
avoids irrelevant factors of two. Moreover |Q_j|<q(x) for 0<j<m:
Cauchy--Schwarz gives the weak inequality, and equality would imply
J^j x=+/-x, impossible in a nonzero E-module for these j.

Enumerate q in {1,...,K}, supports of size at most s in {1,...,m-1}, and
nonzero integer coefficients in {-(K-1),...,-1,1,...,K-1}. Retain precisely
the totally positive profiles. Exact positivity can be checked in
polynomial written time by positivity of the rational multiplication
Gram q_alpha on R. This is a complete bank of all profiles of energy at
most K, whether or not they are represented by the input module.

Its cost is

    K (n K)^{O(s)} poly(written input bits),
    s <= min(n/2-1, exp(O(K^4 log^8(2K)))).               (4)

This is polynomial in n for every fixed K, with a very large exponent.
It is quasipolynomial whenever K^4 log^8(2K)=O(log log n), since then
s=polylog(n). This statement gives no such bound for general K, including
K=polylog(n). Actual Gram content may first be divided out; division by
an arbitrary energy scale does not preserve the required integrality.

The [exact cutoff-two list](TRACE_TWO_PROFILE_RIGIDITY.md) is much sharper
than (1), and should be used there. The recovered bound shows that sparse
positive-profile enumeration has a general arithmetic justification even
when no integral norm factorization exists.

## Exact compression by acquired trace moments

On the set of s-sparse correlation profiles, use the 2s moments

    T_r(x)=sum_(j=1)^(m-1) j^r Q_j(x),  0<=r<2s,        (5)

together with q(x). They are acquired integer quadratic forms in the
original vector coordinates. Equivalently T_r=av(c_r h), with
c_r=(1/2)sum j^r S_j. Their coefficient bit lengths grow by only
O(s log n), in addition to the written G,J arithmetic cost.

These moments determine the sparse correlation vector exactly. Indeed,
the difference of two s-sparse vectors has at most 2s distinct support
indices. Its first 2s moments vanish only if all coefficients vanish,
by the Vandermonde determinant. This argument allows signed coefficients;
no positivity assumption on individual correlations is made.

A deterministic decoder is ordinary exact Prony reconstruction. For each
t=0,...,s, solve the recurrence for the monic degree-t support polynomial
using moments through index 2t-1, test its distinct roots against the
integer interval 1,...,m-1, solve the resulting Vandermonde system, and
verify all 2s supplied moments and the integer coefficient bounds. For
the true support size t, its leading t by t Hankel matrix factors as
V diag(Q_j) V^T and is invertible. Smaller leading minors may vanish for
signed weights; the decoder must not stop at the first singular minor.
The empty profile has all moments zero. Scanning the possible roots
costs polynomially in n and s and avoids an unpriced factoring oracle.

Consequently the trace/norm processor can use 2s+1 shared observables,
not one variable per embedding, while retaining exact identification of
every profile at the stated cutoff. The moment map is a deterministic
exact sparse encoding; this note does not assert a numerical JL
conditioning bound for it.

## The remaining realization problem

After a profile alpha has been identified, one still has to decide

    x in Z^(rn), x != 0, h(x,x)=alpha.                   (6)

This imposes all field-coefficient equations and the original lattice
membership. The sparse profile bank and its exact moment encoding do not
solve (6). In rank one it is a prescribed-norm problem in a fractional
ideal; a principal-ideal oracle alone is insufficient. In larger rank
it is integral Hermitian-value realization. Existing priced line covers,
canonical recognizers and bounded theta decoders can resolve some such
instances, but they are not a uniform realization algorithm.

The full target therefore needs both a better dependence at unrestricted
energy (or a proved reduction to a usable energy range) and uniformly
priced realization/exclusion. This result removes a specific sparsity
objection; it does not assume that tensoring alone supplies either step.

No benchmark was executed to derive this theorem and no frozen run was
modified. Both independent mathematical agents checked the Fourier
normalization, the projection step and the cited primary theorem.
