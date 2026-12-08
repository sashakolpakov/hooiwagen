# Exact sharp gates for the two-dimensional unary trace-power bank

The original-field sharp-product method extends from intrinsic
quadratics to the two-dimensional F-bank

    f_beta(x,y)=Tr_(E/F)(beta*(x+zeta*y)^D),  beta in E, D>=2. (1)

Every written direction has an exactly decidable sharp score in the
original E^+. Complete value normalization retains integer coefficient
rank [E:Q], independently of D. Even D gives paired proper children;
odd D gives exclusion if a direction passes. This is an acquisition,
decision and readout operation, not a theorem that a passing direction
exists for every input or cap. No numerical evaluation was performed.

## Same original metric, explicit diagonal polynomial

Use the hypotheses and linear-first convention of
[the intrinsic quadratic sharp-product theorem](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md).
Thus E=Q(zeta_(2n)), F=Q(w), w=zeta^2, [F:Q(i)]=m=n/4,
tau(zeta)=-zeta, and the actual source L is any unary O_E-ideal
lattice, possibly nonprincipal. In its acquired F-chart,

    H=[[h,p],[w*p,h]],        bar(p)=w*p,
    c=h+zeta*p in E^+ is totally positive.

The exact original-isometry identity is required; an F-only metric
perturbation must not be substituted without checking it. Write

    z=x+zeta*y,          z'=x-zeta*y,
    h_F=c*|z|^2/2+tau(c)*|z'|^2/2,
    q=av_(F^+/Q)(h_F).

Then (1) is exactly

    f_beta=beta*z^D+tau(beta)*z'^D.                    (2)

Although beta is written in E, this is an ordinary homogeneous
F-polynomial in the two F-source variables. The trace map beta->f_beta
is injective: the coefficients of x^D and x^(D-1)y are beta+tau(beta)
and D*zeta*(beta-tau(beta)), so both can vanish only for beta=0.
Discard that zero direction.

## Sharp coefficient and exact original-field comparison

After whitening the diagonal metric, (2) has the form
alpha*Z^D+alpha'*W^D, with |Z|^2+|W|^2=h_F and squared coefficient
magnitudes

    u=2^D*beta*bar(beta)/c^D,          tau(u).          (3)

For t in [0,1] and D>=2,

    t^(D/2)+(1-t)^(D/2)<=1.

Consequently on h_F<=1,

    |f_beta| <= max(|alpha|,|alpha'|),
    max |f_beta|^2 = max(u,tau(u)).                   (4)

The upper bound is attained at one of the two coordinate endpoints
in the real complexified ambient space. No physical source word at
that endpoint is assumed. D=1 is excluded: its sharp coefficient is
u+tau(u), rather than (4).

Both elements in (3) lie in E^+. Select the larger conjugate in each
Gal(E^+/Q)/<tau> pair by exact reference-embedding signs and multiply
the selected elements IN E^+. Denote the resulting element C_beta,D.
As in the quadratic theorem, its degree is at most [E^+:Q], and
exact zero testing plus integral-norm separation gives polynomial-bit
sign decisions without a favorable-margin premise.

Let J_beta=<f_beta(L)>_(O_F) be the COMPLETE actual value ideal. Then

    rho_beta,D = B^(D*m)*C_beta,D/Norm_(F/Q)(J_beta)    (5)

is the exact sharp normalized whole-ball score. Indeed the product of
(4) bounds the squared relative norm by C_beta,D*product h_sigma^D,
and AM--GM bounds the latter energy product by q^(D*m). Dividing by
the Gaussian generator of Norm_(F/Q(i))(J_beta) gives an integer-valued
polynomial. Thus rho_beta,D<1 proves f_beta=0 on all original words
through cap B. Exact equality and refusal are decidable inside E^+.

Numerical D is charged. Computing c^D and 2^D by repeated squaring
does not make the total bit cost polynomial in log(D): coefficient
heights can grow linearly in D. The gate is polynomial in n, D and
written coefficient/ideal height, with the usual external computational
budget distinguished from a mathematical sign result.

## Complete arithmetic and coefficient search dimension

Choose the F-basis 1,zeta of E and expand the TWO columns
f_1,f_zeta in the D+1 binary monomials. Binomial coefficients have
O(D) bits. Apply the existing
[joint q-ordering theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md) to the
actual nonfree rank-two O_F-source. Equivalently, the
[compact divided-power supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
acquires its coefficient module directly from original generators,
followed by the required local value corrections. Binary homogeneous
local interpolation uses D+1 projective nodes; the ordinary lower
simplex uses binomial(D+2,2) nodes. Neither requires all n^D original
generator tuples.

If D is at most the conductor of F, the already proved one-prime
formula S+pi^w_2(D)*C applies. For larger D, the general q-ordering
algorithm includes the additional small odd residue primes; the
one-prime formula is not silently retained.

The result is the exact O_F-value module

    V_D=span_(O_F){(f_1(v),f_zeta(v)):v in L} in F^2.

Its BILINEAR dual is the complete integer-valued coefficient lattice.
For beta=b_0+b_1*zeta, J_beta=(b_0,b_1)*V_D, and ordinary source-F
CRT supplies the exact outer Gaussian norm divisor in (5). Fractional
coordinates, coefficient changes and global lifts are retained.

The coefficient lattice has integer rank 2[F:Q]=n, independent of D.
Its first local Fock squared norm is exactly

    kappa_D(beta)=u+tau(u)
       =Tr_(E/F)(2^D*beta*bar(beta)/c^D).              (6)

The two whitened pure monomials are orthogonal and each has normalized
Fock squared norm one, proving (6). Polarization gives a two-by-two
F-Hermitian coefficient Gram; taking the appropriate rational trace
and transporting the acquired dual basis gives an n-dimensional
integer Gram for coefficient reduction. The degree-D arithmetic
supplier has larger intermediate feature modules, and those costs
remain charged. Small coefficient rank does not prove that reduction
finds a passing sharp direction or globally optimizes (5).

For a supplied power s, the same-variable local contraction also has
the direct formula

    T_s=sum_(j=0)^s binomial(s,j)^2/binomial(D*s,D*j)
                           *u^j*tau(u)^(s-j).        (7)

It lies in F^+ by symmetry. The exact value ideal is J_beta^s and
the original f_beta supplies readout. Formula (7) uses s+1 terms;
the numerical degree D*s, binomial/output heights and field work
are charged. The special three-term recurrence from degree two is
not asserted for general D. The exact sharp gate (5) needs no power.

## Even-degree children and odd-degree exclusion

The original isometry T acts by z->zeta*z and z'->-zeta*z'.
For EVEN D=2s,

    f_beta(Tv)=w^s*f_beta(v).

The F-rational zero lines are therefore paired by T. There is no
fixed F-line because w is nonsquare in F. Complete degree-D
number-field factorization, including infinity, acquires all F-lines;
fresh saturation in the original lattice and the verified J-isometry
retain at most D/2 proper child representatives. The numerical
factorization degree, coefficient/output heights and all child work
are charged as in the existing
[equivariant unary descent](EQUIVARIANT_UNARY_POLYNOMIAL_DESCENT.md).

For ODD D>=3, write A=beta*z^D and A'=tau(beta)*z'^D. A passed
certificate gives both

    A+A'=f_beta(v)=0,
    zeta^D*(A-A')=f_beta(Tv)=0

on every through-cap word, since T preserves that candidate set.
Thus A=A'=0. Nonzero beta and tau(beta) force z=z'=0, hence v=0.
A single passing odd-degree direction therefore EXCLUDES all nonzero
words through the cap. It is not a child-cover claim at a populated
threshold; at such a threshold no odd-degree direction can pass (5).

## The quartic tensor subbank

At D=4, put S=x^2+w*y^2 and P=x*y. Direct expansion gives

    (z^4+z'^4)/2=S^2+4*w*P^2,
    (z^4-z'^4)/(8*zeta)=S*P.

Thus the trace bank is precisely

    span_F {S^2+4*w*P^2, S*P}.                        (8)

For f=a*(S^2+4*w*P^2)+b*S*P, use
beta=a/2+b/(8*zeta). It is a two-dimensional subbank of the complete
three-column quartic pencil, not that whole pencil. The reviewed
[quartic value module](INTRINSIC_QUARTIC_PENCIL_VALUE_MODULES.md)
therefore supplies its complete arithmetic by the linear image

    (v_0,v_1,v_2) -> (v_0+4*w*v_2,v_1).

Take this image BEFORE dualizing. In the actual dyadic local basis,
the full quartic module is A direct_sum pi*A direct_sum A, so (8)
has value module A direct_sum pi*A. Its S*P column consequently
retains the genuine new local tensor divisor. Global integrality and
the exact ray ideal still come from the global image module, not an
assumed global division by pi.

This operation searches a different degree-dependent bank; it is not
merely powering one previously selected quadratic. Its exact sharp
formula does not extend automatically to arbitrary mixtures in the
full quartic bank or to arbitrary higher-degree binary polynomials.

## Odd-degree trace forms do not improve the unary determinant threshold

The odd-degree exclusion statement above is sound, but its sharp
whole-ball test has a stronger arithmetic limitation. Write the actual
unary source in the E-chart as the fractional O_E-ideal I. For odd D,
zeta^D is still a primitive root, and 1,zeta^D form an O_F-basis of
O_E. The rotations of each x in I therefore show

    J_beta=Tr_(E/F)(beta*I^D).                        (9)

Indeed the O_E-ideal generated by the powers x^D, x in I, is I^D:
at each prime some actual x attains the valuation of I. The two
rotations supply the full O_F-trace image of beta*O_E*x^D, and
summing proves (9). This argument uses nonfree ideal valuations;
it does not assume a global generator of I.

Set M=2*beta*I^D. At every odd prime Q of F, E/F is unramified.
At an inert prime, the trace ideal Tr(M/2) has the same Q-exponent
as M. At a split pair with exponents a,b it has exponent min(a,b),
which is at most (a+b)/2. These statements hold for negative
exponents as well.

At the unique dyadic primes, let P_E and P_F denote their ideals.
Then P_E^2=P_F*O_E and

    Tr_(E/F)(P_E^k/2)=P_F^floor(k/2),   k in Z.

For even k this follows from Tr(O_E)/2=O_F. For odd k, use
P_E=(1-zeta)O_E: its trace divided by two is contained in O_F and
contains one because Tr(1-zeta)=2. Multiplying by any integer power
of P_F proves the displayed formula for all fractional exponents.
Taking absolute ideal norms prime by prime yields

    Norm_(F/Q)(J_beta) <= sqrt(Norm_(E/Q)(M)).         (10)

Let N_c=Norm_(E^+/Q)(c) and N_I=Norm_(E/Q)(I), both positive.
The original Gram determinant in an actual Z-basis is

    det(G)=(N_c*N_I)^2.

The canonical dyadic power basis has determinant one for the averaged
trace metric, scaling by c contributes N_c^2, and passage to I
contributes N_I^2; this also proves the formula for fractional charts.

For each Galois pair max(u,tau(u))>=sqrt(u*tau(u)). Thus (3) gives

    C_beta,D >= 2^(D*m)*sqrt(Norm_(E/Q)(beta))/N_c^(D/2).

On the other hand, (10) bounds the denominator in (5) by
2^(2m)*sqrt(Norm_(E/Q)(beta))*N_I^(D/2). Cancelling gives the exact
uniform lower bound

    rho_beta,D >= 2^((D-2)*m)
                    *[B/det(G)^(1/n)]^(D*m).        (11)

Consequently a passing odd degree D>=3 requires

    B < 2^(2/D-1)*det(G)^(1/n) < det(G)^(1/n).      (12)

But the latter interval is already excluded without a trace-form
search: for nonzero x in I, Norm_(E/Q)(x)>=N_I, and AM--GM gives
q(x)>=det(G)^(1/n). Therefore this odd trace subfamily does not
extend the existing unary determinant cutoff. This is a limitation
of the specific sharp trace-form gate, not of general odd polynomial
certificates, post-norm mixtures, conditioned methods or tensors.
The even-degree trace bank does not satisfy the rotation argument
(9), so the conclusion does not dispose of its joint value corrections.

The parent proposed the trace-bank extension and its parity refinement.
The peer independently derived the metric factors, sharp maximum,
arithmetic interface, Gram, quartic specialization and readout above,
then independently verified the parent's odd-degree limitation
(9)--(12), including fractional ideals and the dyadic trace formula.
The parent completed full-text review through (8) and separately
confirmed the derivation of (9)--(12). The proof auditor completed full
saved-text review of the sharp/Fock formulas, parity readout, arithmetic
interface, fractional trace ideals and odd-degree limitation.
No numerical probe, candidate
evaluation or frozen-artifact change occurred.
