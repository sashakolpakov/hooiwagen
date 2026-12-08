# Positive profiles can require superpolynomial support in their mean

Positivity does not improve the conductor-independent Cohen support bound
to a polynomial in the mean trace. This conclusion concerns expanded
power-basis support. It does not rule out compact products, circuits, or
tensor descriptions, and it does not assert that the word attaining the
constructed profile is shortest.

Belov and Konyagin prove that, for every integer N>=3, there is a
nonnegative cosine polynomial

    T_N(theta)=a_0+sum_(j=1)^N a_j cos(j theta)

with positive integer a_j for every 1<=j<=N and

    a_0=O(log^3 N).                                      (1)

The precise primary result is Theorem 0.5(2), printed p.1129, with the
definitions on pp.1125--1126 of
[An estimate of the free term of a non-negative trigonometric polynomial
with integer coefficients](https://doi.org/10.1070/IM1996v060n06ABEH000095),
Izvestiya: Mathematics 60:6 (1996), 1123--1182. The primary
[MathNet page and English PDF](https://www.mathnet.ru/eng/im95) were read.
Its Corollary 0.2 also gives an explicit construction with a weaker
O(log^5 N) bound. We use only the existence statement (1), not an
unimplemented efficient construction. Rounding a_0 upwards preserves
nonnegativity if its convention permits a nonintegral constant term.

Let n be the least power of two strictly larger than 2N and let
zeta=zeta_(2n). Define

    alpha_N=2 ceil(a_0)+1+sum_(j=1)^N a_j(zeta^j+zeta^(-j)).

Every conjugate is at least one, by substituting the corresponding angle
into T_N. Thus alpha_N is a totally positive integer. Its normalized
trace and power-basis support satisfy

    K_N=av(alpha_N)=2 ceil(a_0)+1=O(log^3 n),
    |supp_power(alpha_N)|=2N+1=Theta(n).                  (2)

There is no aliasing: j and n-j are distinct for j<=N<n/2, and
zeta^(-j)=-zeta^(n-j). In particular, for every fixed exponent c,
the support in (2) exceeds K_N^c for sufficiently large N. Equivalently
the family has support at least exp(Omega(K_N^(1/3))), with constants
interpreted through the upper bound in (1).

This is not caused by enormous coefficients. Fourier positivity gives
|a_j|/2<=a_0, since a_j/2 is a Fourier coefficient of the nonnegative
function T_N and its mean is a_0. All power coefficients in (2) therefore
have O(log log n) bits.

The multiplication Gram

    q_alpha(x)=av(alpha_N x bar(x)),  x in Z[zeta],

is an integral positive marked unary input, and the public word 1 has
energy K_N and exactly the profile alpha_N. Thus a complete bank of
profiles of all words through the stated cap really must include dense
profiles on valid inputs. This does not prove that 1 is a shortest word,
nor that alpha_N occurs in a canonical unitary ideal. A stronger theorem
restricted to minimum profiles requires an additional argument. The later
[minimum-profile transfer](SPARSE_SCHUR_PROFILE_CORRECTIONS.md) supplies it:
replace alpha_N by alpha_N+K_N. The new free unary minimum is 2K_N,
its only minima are signed monomials, and their common profile retains
all the nonconstant coefficients above. That continuation also gives a
successful sparse positive metric correction for this dense family;
this individual monotone family supplies no lower bound against sparse factors.

The result is consistent with
[COHEN_SPARSE_POSITIVE_PROFILES](COHEN_SPARSE_POSITIVE_PROFILES.md), which
recovers the older antisymmetrizer theorem in
[CORRELATION_ROUTE](../../CORRELATION_ROUTE.md) and its Sanders refinement
in [SHORT_GALOIS_CLASS_RELATIONS](../../SHORT_GALOIS_CLASS_RELATIONS.md): fixed
energy still implies conductor-independent support, but a universal
polynomial dependence on energy is false. The Belov--Konyagin paper
constructs the polynomials using admissible sequences and monotone
coefficient counting functions, not by the sparse-factor construction
used in the repository's norm banks. We have not established a lower
bound on the size of any other representation of these polynomials.
In particular, dense coefficient support is not an objection to the
user's proposal to tensor a small number of structured factors.

## A sparse-block acquisition that covers this dense family

The primary theorem supplies monotone coefficients, which give a compact
representation rather than a tensor-size obstruction. Set a_(N+1)=0 and
d_L=a_L-a_(L+1). Then

    sum_(j=1)^N a_j(zeta^j+zeta^(-j))
      =sum_(L=1)^N d_L sum_(j=1)^L(zeta^j+zeta^(-j)),
    d_L>=0,  sum_L d_L=a_1<=2a_0<K_N.                  (3)

At most K_N-1 of these integer block weights are nonzero. A geometric
block has a division-free O(log n)-gate circuit: for
F_L(z)=sum_(j=0)^(L-1) z^j, use
F_(2L)=F_L(1+z^L) and F_(2L+1)=F_(2L)+z^(2L).
Equation (3) therefore has O(K_N log n) gates and at most K_N distinct
block lengths, despite its Theta(n) coefficient support. This is a
specific positive compression of the counterfamily.

The corresponding acquisition works for arbitrary marked input words.
Write h(x,x)=q+sum_(j=1)^(m-1)Q_j S_j, put Q_m=0, and define

    D_j=Q_j-Q_(j+1),
    V=sum_(j=1)^(m-1)|D_j|.

If V<=v, the integer difference vector has at most v nonzero entries.
The 2v acquired integer quadratic observations

    M_r(x)=sum_(j=1)^(m-1) j^r (Q_j(x)-Q_(j+1)(x)),
    0<=r<2v,

determine D exactly by the signed Prony argument in
[COHEN_SPARSE_POSITIVE_PROFILES](COHEN_SPARSE_POSITIVE_PROFILES.md).
Recover Q_j=sum_(L>=j)D_L afterwards. Observation coefficient heights
are O(v log n) plus the original written height. Decoding costs
polynomially in n, v and the moment bit length.

A complete profile bank for q<=K and V<=v is acquired by enumerating
signed difference supports and weights of total absolute weight <=v,
then checking total positivity. Its cost is

    K (n(v+1))^{O(v)} poly(written input bits).           (4)

In particular, if Q_1>=...>=Q_(m-1)>=0, then
V=Q_1<=K-1 by strict Cauchy--Schwarz. Thus this whole class, including
(2), has quasipolynomial profile acquisition when K is polylogarithmic
in n. The finitely many dyadic Galois changes of coefficient indexing
can also be tried, with an additional O(n) factor and polynomial exact
transport cost. No numerical sampling is needed for this branch.

Equation (4) is complete for its stated variation budget. Neither
positivity nor shortestness has been shown here to force that budget
on every input. Profile realization in an ideal or higher-rank module
also remains separate. This branch illustrates why expanded support
alone is too coarse to assess structured tensor acquisition.

The signed-difference/Prony mechanism itself also has repository
antecedents, including
[WEIGHTED_RADIX_CARRIES](../../WEIGHTED_RADIX_CARRIES.md) and
[NATIVE_JUMP_DIRECTION_SEARCH](../../NATIVE_JUMP_DIRECTION_SEARCH.md).
Here it is applied to integral Hermitian correlation profiles, with
their endpoint and energy bounds, rather than a histogram or carry law.
The block length L is a field-frequency parameter. These Hermitian
profiles and all the acquired moments remain quadratic polynomials in
the original lattice vector; L is not a new physical tensor degree.

## Comparison with the existing complete Fourier bank

[FOURIER_SQUARE_RECOVERY](../../FOURIER_SQUARE_RECOVERY.md), in its
section on bounded mean absolute value, already acquires a complete
superset of all such positive profiles at cost

    2^{O(K^2 log^2(2n))} poly(input bits).

Its rational Fourier-atom convex-prefix tests count all surviving
prefixes, including those with no integral completion, by an empirical
approximation argument. It applies to every module rank. Consequently
the dense family (2) does not defeat that bank, and the difference-sparse
branch above is not new bounded-cap coverage. Its specific benefit is
the exact 2s-observable encoding and structured block readout when the
differences have s nonzero positions. The complete Fourier bank already
has quasipolynomial cost at every polylogarithmic numerical cap.

The free-unary part of that earlier note also retains an integral field
square and reconstructs vectors by field root finding. The unpriced
steps left at general nonfree input are not removed by producing a
positive profile alone. At unrestricted cap, the K^2 exponent of the
Fourier bank is itself outside the desired bound.

No arithmetic experiment or frozen artifact was changed. The proof
auditor independently checked the primary statement, dyadic conversion,
coefficient-height bound and the distinction between an attained and a
minimum profile.
