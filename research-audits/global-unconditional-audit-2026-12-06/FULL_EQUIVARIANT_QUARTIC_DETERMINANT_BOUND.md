# A determinant bound for the full positive equivariant quartic bank

The complete three-column bank (S^2,S*P,P^2), with exact joint value
saturation, still cannot certify the saved degree-32 cap 8 by a strict
whole-ball norm-ray bound. This is a theorem for EVERY direction in
that positive equivariant quartic space, not a failed coefficient search.
It is separate from the narrower
[trace-bank preflight](INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT.md).

The statement does not cover arbitrary homogeneous quartics, higher
mixed banks, post-norm sums, affine or nonholomorphic observables,
conditioned domains, or genuine higher-rank block mixtures. No new
candidate arithmetic or experiment was performed.

## Scope and exact local coordinates

Let E/F be the original dyadic quadratic step, with E=Q(zeta_(2n)),
F=Q(w), w=zeta^2, n=4m and F containing Q(i). The source is the
fractional O_E-ideal I with original metric

    q=av_(E^+/Q)(c*z*bar(z)),       c totally positive.

Put Delta=det(G)^(1/n), N_c=Norm_(E^+/Q)(c),
N_I=Norm_(E/Q)(I), so Delta^(2m)=N_c*N_I. In the relative chart
z=x+zeta*y, z'=x-zeta*y, the local F-metric is

    h_F=c*|z|^2/2+tau(c)*|z'|^2/2.

Every positive-character quartic has a unique representation

    f=beta*z^4+gamma*z^2*z'^2+tau(beta)*z'^4,
    beta in E, gamma in F.                            (1)

This is exactly span_F(S^2,S*P,P^2), not the full five-dimensional
space of binary quartics. The source root action scales (1) by w^2.

Let J_f=<f(I)>_(O_F) be its COMPLETE value ideal. At any F-prime,
choose a generator t of the localized E-ideal, allowing a generator
in the semilocal total quotient algebra at split primes. Substitute
z=t*(X+zeta*Y). Put

    beta*t^4=r+s*zeta,
    gamma'=gamma*(t*tau(t))^2.

In the local (S^2,S*P,P^2) coordinates, (1) then has coefficients

    a=2r+gamma',       b=8w*s,       d=4w*(2r-gamma'). (2)

All of these statements allow fractional ideals and coordinates.

## Full arithmetic bound, including the tensor divisor

At the dyadic prime pi=1-w, the previously proved
[complete quartic value module](INTRINSIC_QUARTIC_PENCIL_VALUE_MODULES.md)
on the free local source is A direct_sum pi*A direct_sum A.
Consequently

    (J_f)_pi=(a,pi*b,d).                             (3)

This already includes the new SP tensor division and every linear
combination in the FULL three-column bank. Put j=v_pi(J_f) and
r_F=v_pi(2)=[F:Q]=2m. Equation (2) gives

    r=(4w*a+d)/(16w),       s=b/(8w).

Since v(a),v(d)>=j and v(b)>=j-1,

    v_pi(r)>=j-4r_F,
    v_pi(s)>=j-1-3r_F>=j-4r_F.

The last inequality uses r_F>=1. Hence

    v_(1-zeta)(beta*t^4)>=2j-8r_F,
    j<=4r_F+v_(1-zeta)(beta*t^4)/2.                  (4)

At every odd F-prime the residue size is at least five, exceeding
the degree four. The q-ordering coefficient/value theorem therefore
identifies the local value ideal with the coefficient ideal (a,b,d).
The inverse relations above have unit denominators there, so this
ideal contains both r and s. At an inert place its norm is at most
the square root of the E-ideal norm of beta*t^4; at a split pair
the same assertion follows from minimum <= average of the two
component valuations. Combining with (4), for beta!=0,

    Norm_(F/Q)(J_f)
        <=2^(8m)*sqrt(Norm_(E/Q)(beta*I^4)).           (5)

No individual-column normalization has replaced the full module in
this argument. In particular (5) survives arbitrary coefficient
selection and complete joint arithmetic saturation.

## Geometric endpoint bound

Let C_f be the product, over the m real embeddings of F, of the sharp
local coefficient max_(h_F<=1)|f|^2. At the endpoints z'=0 and z=0,
the mixed term in (1) vanishes. These two endpoint squared values are

    16*beta*bar(beta)/c^4,
    16*tau(beta*bar(beta))/tau(c)^4.

Therefore the local maximum is at least their maximum and hence at
least their geometric mean. Taking the product gives

    C_f>=2^(4m)*sqrt(Norm_(E/Q)(beta))/N_c^2.          (6)

The normalized whole-ball sharp score at cap B is
B^(4m)*C_f/Norm(J_f). Combining (5)--(6) proves

    rho_f >= [B/(2*Delta)]^(4m)       if beta!=0.     (7)

The exceptional beta=0 case is explicit. Then
f=gamma*Norm_(E/F)(z)^2. Local ideal generators show

    J_f=gamma*Norm_(E/F)(I)^2.

The local maximum of |z^2*z'^2|^2 is 1/(c*tau(c))^2;
both local energy contributions are equal at the maximum. Norms and
the scalar gamma cancel exactly, giving

    rho_f=[B/Delta]^(4m)              if beta=0.      (8)

Thus the ENTIRE positive equivariant quartic bank refuses any strict
whole-ball norm-ray test at B>=2*Delta. Any valid Fock/SOS/reference
upper bound is at least this sharp value. Powers of one such direction
have the corresponding powered sharp score and ideal J_f^s, so do not
evade (7)--(8). This does not address mixtures in a different higher-
degree bank or restrictions to a smaller conditioned domain.

The constant two in (7) is attained: on the canonical free source
I=O_E, H=I_2, take f=P^2=x^2*y^2. Then Delta=1, J_f=O_F,
the local sharp squared coefficient is 1/16, and the exact score is
(B/2)^(4m). Thus the uniform constant in this bound cannot be
improved merely by sharpening its endpoint or ideal estimates.

## Saved-input consequence and status

For the already verified degree-32 input, the stored unary determinant
certificate gives Delta<=3 and the proposed cap is 8. Consequently
every nonzero beta direction in this full quartic bank has

    rho_f >= (4/3)^32 > 1,

and a pure-norm-square direction also refuses by (8). This is a
read-only consequence of the existing bound; no new quartic direction,
ideal, sharp value, determinant or power was evaluated. The original
SVP interval remains unresolved. The existing complete quartic module
theorem remains valid and useful arithmetic; it does not supply the
missing geometric capture on this input.

The peer derived (2)--(8); the parent and independent proof auditor
each checked the derivation, including the dyadic value module,
fractional sources, odd primes and the pure-norm-square exception.
The auditor completed full saved-text review, including the attainment
example; see [the consolidated audit](INTRINSIC_TRACE_PREFLIGHT_INDEPENDENT_AUDIT.md).
The parent also completed full saved-text review, including the
canonical P^2 attainment and saved-bound consequence. No executable or
frozen artifact was changed, imported or run.
