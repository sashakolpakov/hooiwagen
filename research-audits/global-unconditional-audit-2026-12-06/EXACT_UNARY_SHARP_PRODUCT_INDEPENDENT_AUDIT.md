# Exact sharp products for the equivariant unary pencil

Independent proof review: the parent's proposed algebraic reduction is
sound. It yields a deterministic polynomial-bit exact sharp-score gate
for the intrinsic quadratic pencil, without a favorable-margin or fixed
precision promise. It does not prove that an acquired direction passes.
No saved row, power, interval or norm was evaluated for this review.

## Metric and polynomial identities

Let E=Q(zeta_(2n)) have dyadic degree n>=4, put F=Q(w), w=zeta^2,
and let tau be the nontrivial automorphism of E/F. Set m=[F:Q(i)]=n/4.
Use the linear-first Hermitian convention

    h_F(x,y) = (x,y) H (bar x,bar y)^T.

In a unary orbit chart multiplication by zeta sends (x,y) to (w*y,x).
Its isometry condition, together with Hermitian symmetry, gives

    H00=H11=h,       H10=w*H01=bar(H01).

Consequently c=h+zeta*H01 is in E^+, and

    h_F(x,y) = (c*|x+zeta*y|^2
                    +tau(c)*|x-zeta*y|^2)/2.             (1)

Expansion verifies the x*bar(y) coefficient H01 and the y*bar(x)
coefficient w*H01. Positivity of H at every real place makes c totally
positive. Equation (1) has the correct relative-trace normalization;
the original energy is q=av_F(h_F).

For the nonzero intrinsic quadratic

    f=a*(x^2+w*y^2)+b*x*y,       a,b in F,

put beta=a/2+b/(4*zeta). Then, exactly,

    f=beta*(x+zeta*y)^2+tau(beta)*(x-zeta*y)^2.            (2)

Whitening the two diagonal coordinates of (1) gives squared Takagi
values

    u=4*beta*bar(beta)/c^2,       tau(u).                 (3)

Both are in E^+. Complex conjugation commutes with tau. In fact beta
cannot vanish unless a=b=0, since zeta is not in F, so both values are
strictly positive for a nonzero pencil member. Their sum and product
are the already reviewed kappa and delta. In particular

    kappa^2-4*delta = (u-tau(u))^2.

Thus all square roots needed by this particular quadratic gate already
lie in the specified abelian real field. Generic binary quadratics
outside the equivariant pencil are not covered by this assertion.

## Exact embedding choices and the score

Represent Gal(E^+/Q) by the odd integers a with 1<=a<n, acting by
zeta->zeta^a on real elements. The tau-pair of a is n-a. Choosing
odd a<n/2 gives exactly m pairs. At the distinguished real embedding,
test the exact sign of sigma_a(u-tau(u)) and retain the larger of
sigma_a(u), sigma_(n-a)(u). Equal values permit either choice.

The product R of the m selected field elements belongs to E^+ and
at the distinguished embedding is precisely the product of the larger
Takagi squared values. The maximizing pattern need not be invariant
under the Galois group; membership of each factor and their product
in E^+ is all that is required.

Let J be the COMPLETE value ideal of f on the actual source, including
all fractional or nonfree source conditions. If gamma generates the
Gaussian ideal norm of J, then Norm_(F/Q(i))(f)/gamma is integer-valued.
The local sharp bounds and AM--GM give

    |Norm_(F/Q(i))(f(z))/gamma|^2
       <= R*q(z)^(2m)/Norm_(F/Q)(J).                     (4)

The exact sign of

    B^(2m)*R-Norm_(F/Q)(J)                              (5)

therefore decides the strict sharp test. A negative sign forces f=0
on all original words through cap B. A nonnegative sign refuses this
whole-ball sharp test. It also rules out strict same-variable Fock-power
capture of this fixed normalized ray, since T_s>=lambda^s at each
place and J_(f^s)=J^s. It does not refuse other mixtures, conditioned
domains or enlarged banks. The original quadratic readout is unchanged.

## Height and deterministic bit cost

Take the exact input height to include H, a,b, the cap, and J's norm
and source bindings. Field addition, inversion and multiplication
produce (3) with polynomial written height. Cyclotomic automorphisms
are signed permutations of the power-basis coefficients. There are
O(n) factors in R; repeated exact multiplication increases logarithmic
height polynomially in n and the input height. The same holds for (5).

Here is an explicit separation argument, rather than a margin promise.
Write a nonzero real comparison as A/D, with A an integral cyclotomic
element and D a positive integer. In the power basis let L be the sum
of absolute coefficients of A; every conjugate has modulus at most L.
For d=[E^+:Q], integrality and A!=0 imply

    1 <= |Norm_(E^+/Q)(A)|,
    |A at the distinguished embedding| >= L^(-(d-1)).

Hence the comparison's absolute value is at least
1/(D*L^(d-1)). Its logarithmic inverse is polynomial in n and its written
height. Exact zero is detected directly from the field coefficients,
before any real approximation is attempted.

Deterministic real-algebraic sign algorithms therefore need only
polynomial precision and bit work. One implementation represents
E^+ by theta=zeta+zeta^-1, isolates its largest real root by an exact
Sturm procedure, and evaluates the comparison with certified rational
intervals. The fixed Chebyshev minimal polynomial, coefficient
conversion and interval error bounds all have polynomial written size.
No arbitrary compositum of independent quadratic extensions is formed.

The gate uses O(n) such signs and polynomially many exact field
operations. Costs of acquiring the actual coefficient lattice, complete
value ideal and candidate rows remain separate. The proof applies to
arbitrary invariant unary metrics and sources in the verified orbit
chart; no free or canonical ideal is assumed. It supplies an exact
test, not a uniform successful-direction or global SVP theorem.

## Saved-theorem review

The complete [peer theorem](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md)
was subsequently read in full. Its metric and Takagi identities,
automorphism representatives, tie handling, score normalization,
equivalence with eventual same-variable power capture, exact sign
algorithm and polynomial-height scope all pass independent review.
Only row-vector notation and the distinction between a negative
comparison and a positive-valued score required wording clarification.
No numerical computation was needed for this review.
