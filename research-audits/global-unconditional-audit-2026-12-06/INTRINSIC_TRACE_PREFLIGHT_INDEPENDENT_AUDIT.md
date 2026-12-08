# Independent trace-bank preflight review

The complete saved texts of
[INTRINSIC_TRACE_POWER_SHARP_PRODUCTS](INTRINSIC_TRACE_POWER_SHARP_PRODUCTS.md)
and [INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT](INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT.md)
pass independent review. No candidate, determinant, norm, power or root
interval was evaluated for this review.

For all D>=2, whitening gives the two pure monomials with squared
coefficients u=2^D*beta*bar(beta)/c^D and tau(u). The sharp maximum,
first Fock norm, s+1-term powered contraction, coefficient rank n and
charged numerical-degree scope all check. Even-degree F-lines occur
in nonfixed J-pairs. Odd-degree vanishing plus its rotated equation
forces the original word to be zero.

The general even-D dyadic span also checks. H_D is integral and
vanishes on all four residue pairs; at (1,pi) its first term has
valuation one and all other odd terms valuation at least three.
Removing the even coefficient using the value 1 gives exactly
A direct_sum D*pi*zeta*A. For D a power of two, an inert odd-residue
failure would force q+1 to divide D. Because q=1 modulo four this
cannot happen. Split residue coordinates and Nakayama complete the
odd-prime argument at every precision. No such odd-prime claim is
silently made for general even D.

The fractional trace ideals, their global norm constants, and the
determinant convention detG=(Norm_(E^+/Q)c*Norm_(E/Q)I)^2 agree.
The quadratic threshold, D4/D8 thresholds and the determinant-only
D>=16 power-of-two regime follow with the displayed constants.
The odd-family appendix's identity J=Tr(beta I^D) and formula
Tr(P_E^k/2)=P_F^floor(k/2) hold for all integer k, including fractional
ideal exponents. Its no-improved-threshold conclusion is correctly scoped.

A read-only selection from the inherited degree-32 case confirms
original_bound={determinant:23725150497409, energy_grid:1, lower:3},
cap 8, and source SHA-256
`ad5c81c92b80916d711dc3f06f8e1fb9c3983c78af2f9aa4cafbc9fd08c3d69b`.
The prior determinant certificate therefore gives Delta<=3. Every
intrinsic quadratic direction has rho>=(4/3)^16>1, independently of
coefficient reduction or later pure powers.

The native-sharp operation was withdrawn before sealing or execution.
Its partial checker is preserved with exact completion and review scope
in [CHECKER_SOURCE_STATUS](unary-native-sharp-gate/CHECKER_SOURCE_STATUS.md).
No new SVP bound follows: the input remains UNKNOWN 3–9.

Separately, the subsequently proposed full positive-quartic preflight
checks by derivation. For beta*t^4=r+s*zeta and gamma'=gamma*(Nt)^2,
the (S²,SP,P²) coefficients are a=2r+gamma', b=8ws,
d=4w(2r-gamma'), and J=(a,pi*b,d). Recovering r,s yields
NormJ<=2^(8m)*sqrt(Norm_E(beta I^4)). Endpoint capacity then gives
rho>=(B/(2Delta))^(4m) when beta!=0. For beta=0 the exact score is
(B/Delta)^(4m). This applies to the entire positive equivariant
quartic bank, not to arbitrary quartics or enlarged/conditioned banks.
The complete subsequently saved
[quartic determinant bound](FULL_EQUIVARIANT_QUARTIC_DETERMINANT_BOUND.md)
also passes full-text review, including odd-prime ideal containment,
fractional sources and the pure-norm-square exception. The constant
two is attained by the canonical direction P², consistent with the
stated threshold.

## Two index-four pure-trace extensions

The following two additional derivations pass independent review. They
concern pure traces, not arbitrary four-coordinate mixtures. No candidate
arithmetic was performed.

Let E/F/K be consecutive quadratic steps, and write m=[F:Q(i)]. For
D=2 modulo 4, put g=Tr_(E/F)(beta*z^D) and f=Tr_(F/K)(g). Rotation by
zeta multiplies g by w^(D/2); since D/2 is odd, 1 and this multiplier
form an O_K-basis of O_F. Therefore the full value ideals obey

    J_f=Tr_(F/K)(J_g),
    Norm(J_f)<=2^m*sqrt(Norm(J_g)).

At each K-place, the two intermediate sharp values lambda_1,lambda_2
become 2^D*max(lambda_1,lambda_2) for the four-coordinate metric. Thus
C_4^2>=2^(D*m)*C_2, and the normalized scores satisfy

    rho_4^2>=2^((D-2)*m)*rho_2.

A strict index-four pure-trace pass consequently implies an intermediate
index-two pass at the same degree and cap. The rotation argument does
not prove this ideal identity when four divides D.

For D=4 there is a separate bound. Put k=[K^+:Q], zeta^4=v in K, and
let W be the O_K-span of fourth powers on O_E. Its coefficient module
in the basis (1,zeta,zeta^2,zeta^3) is

    C=diag(1,4,2,4)*O_K^4.

At the dyadic prime pi of K, q-ordering gives pi^3*C contained in W,
because w_2(4)=3. At odd primes the residue size is at least five, so
W=C=O_E locally. For a local source generator t and
alpha=beta*t^4=sum_r b_r*zeta^r, the trace image of alpha*C is generated
by (4*b_0,16*v*b_3,8*v*b_2,16*v*b_1). Hence, writing j=v_pi(J_f),

    j<=3+4*v_pi(2)+min_r v_pi(b_r)
      <=3+4*v_pi(2)+v_(1-zeta)(alpha)/4.

The distinct four residue classes of the summands' valuations justify
the final inequality even for fractional alpha. Since v_pi(2)=2*k,
global localization gives

    Norm(J_f)<=2^(8*k+3)*Norm_E(beta*I^4)^(1/4).

The four geometric endpoints give
C_f>=2^(8*k)*Norm_E(beta)^(1/4)/Norm_(E^+/Q)(c).
Using Delta^(4*k)=Norm_(E^+/Q)(c)*Norm_E(I) yields

    rho_4>=2^(-3)*(B/Delta)^(4*k).

For the saved degree-32 input, k=4 and B/Delta>=8/3, so this pure
index-four quartic trace bank also cannot pass. This adds no new
minimum certificate or experimental result.
