# Determinant preflight for complete intrinsic trace banks

This is a symbolic bound for ALL directions in specified unary trace
banks, not merely a tested or reduced coefficient list. It uses no new
candidate evaluation. It does not apply to the full three-dimensional
quartic bank, general post-norm mixtures, affine observables or arbitrary
tensor certificates.

Use the original unary notation of
[the exact sharp theorem](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md):
E/F quadratic, E=Q(zeta_(2n)), F=Q(w), w=zeta^2, n=4m,
q=av_(E^+/Q)(c*z*bar(z)), and fractional source ideal I. Set

    Delta=det(G)^(1/n),
    N_c=Norm_(E^+/Q)(c),   N_I=Norm_(E/Q)(I).

Then det(G)=(N_c*N_I)^2 and Delta^(2m)=N_c*N_I.
For degree D let f_beta=Tr_(E/F)(beta*z^D), beta!=0. Retain the
complete source ideal J_beta and sharp score rho_beta,D of
[the trace-power extension](INTRINSIC_TRACE_POWER_SHARP_PRODUCTS.md).

## Complete local power spans

Write A=O_F and B=O_E=A direct_sum zeta*A. The A-module spanned by
all squares of B-elements is exactly

    W_2=A direct_sum 2*zeta*A.                        (1)

Containment follows by expansion. Conversely 1 is a square and
(1+zeta)^2-(1+w)*1=2*zeta, proving equality globally.

At the dyadic prime pi=1-w, let D>=4 be EVEN. The odd part of
(x+zeta*y)^D is D*zeta*H_D(x,y), where

    H_D=sum_(odd j) [binomial(D,j)/D]
                       *w^((j-1)/2)*x^(D-j)*y^j.

All its coefficients are dyadically integral because
binomial(D,j)/D=binomial(D-1,j-1)/j and j is odd. Over the residue
field F_2, H_D vanishes on both axes and at (1,1): its residue there
is the reduction of 2^(D-1)/D, which is even for every even D>=4.
Thus every H_D value
is divisible by pi. At (1,pi), its j=1 term is pi and all other
terms have valuation at least three, so its valuation is EXACTLY one.
Since 1 is already a D-th power, the even coefficient can be removed
by an A-linear combination. This proves the complete dyadic module

    (W_D)_pi=A_pi direct_sum D*pi*zeta*A_pi.          (2)

This is an all-precision module identity. The high numerical exponent
does not require enumeration of deeper residues.

For D=4, (2) also follows from the exact quartic SP correction. In
fact W_4=A direct_sum 4*pi*zeta*A globally: the ideal of SP values
is (pi), witnessed by SP(1,1)=1+w, and (1+w)=(pi) as ideals in
this dyadic field. The statement includes F=Q(i).

For every POWER OF TWO D=2^s, W_D=B at every odd prime of F. At a
split prime, the independent two residue components contain the power
values (1,0),(0,1). At an inert prime with residue size q, the source
residue field is F_(q^2). Its D-th powers span the full two-dimensional
F_q-space: otherwise all nonzero D-th powers would lie in F_q^*,
forcing q+1 to divide D. But F contains i, hence q=1 modulo four;
q+1 is twice an odd integer greater than one and cannot divide a
power of two. A residue-spanning pair lifts to a unit determinant,
so equality holds at all precisions by Nakayama. Consequently (2)
globalizes for powers of two D>=4. For general even D, (2) remains
valid dyadically, but this odd-prime assertion is not claimed.

## Trace-ideal bounds on arbitrary fractional sources

At any prime Q of F, I_Q=t*B_Q for a generator in the semilocal
total quotient algebra. This includes a split Q and does not assert
global principality. Therefore

    (J_beta)_Q=Tr_(E/F)(beta*t^D*W_D,Q).              (3)

For D a power of two, odd Q gives the trace of the full ideal
beta*I^D. At an inert prime it preserves the exponent; at a split
pair with exponents a,b the trace exponent is min(a,b). Its norm
contribution is therefore at most the square root of the corresponding
E-ideal norm, including negative exponents.

At the unique dyadic prime, put r=v_pi(2)=[F:Q]=2m and write
alpha=beta*t^D=a+b*zeta. Let A_0=v_pi(a), A_1=v_pi(b), with infinity
for zero. Then

    v_(1-zeta)(alpha)>=2*min(A_0,A_1).                (4)

Equation (1) and Tr(a+b*zeta)=2a give, for D=2,

    (J_beta)_pi=(2a,4w*b),
    v_pi(J_beta)<=2r+v_(1-zeta)(alpha)/2.             (5)

For D=2^s>=4, equation (2) gives

    (J_beta)_pi=(2a,2D*pi*w*b),
    v_pi(J_beta)<=(s+1)r+1+v_(1-zeta)(alpha)/2.       (6)

These bounds follow by bounding the minimum of the two displayed
generator valuations by the larger constant plus min(A_0,A_1),
then applying (4). Fractional ideals cause no change. Multiplying
the local norm inequalities proves

    Norm_(F/Q)(J_beta)
       <=2^(4m)*sqrt(Norm_(E/Q)(beta*I^2))         (D=2),
       <=2^((2s+2)m+1)*sqrt(Norm_(E/Q)(beta*I^D)) (D=2^s>=4). (7)

These bounds already include every possible fixed divisor of a
direction in the respective trace bank.

## Uniform sharp-score lower bounds

Paired maximum is at least paired geometric mean. With
u=2^D*beta*bar(beta)/c^D, the selected product satisfies

    C_beta,D>=2^(D*m)*sqrt(Norm_(E/Q)(beta))/N_c^(D/2).

Insert (7) into B_cap^(D*m)*C_beta,D/Norm(J_beta) and cancel beta:

    rho_beta,2 >= [B_cap/(2*Delta)]^(2m),             (8)
    rho_beta,D >=2^((D-2s-2)m-1)*[B_cap/Delta]^(D*m)
                                      for D=2^s>=4. (9)

Thus EVERY quadratic direction refuses the strict sharp test when
B_cap>=2*Delta. The full two-column quartic TRACE bank refuses when

    B_cap>=2^(1/2+1/(4m))*Delta.                      (10)

At D=8, a pass requires B_cap<2^(1/(8m))*Delta. For powers of two
D>=16, (D-2s-2)m-1>0, so a pass requires B_cap<Delta, which is
already excluded by the elementary unary norm/AM--GM bound.

These are bounds on complete banks after exact saturation and arbitrary
coefficient selection, not on a particular LLL output. Same-variable
powers of a refused sharp direction cannot change the conclusion.
The full quartic bank (S^2,S*P,P^2) contains an additional direction
outside (S^2+4wP^2,S*P); this note does not prove its refusal.

## Read-only consequence for the saved degree-32 input

The immutable degree-32 acquisition initializes its lower bound from
the rounded unary determinant bound and subsequently only raises it.
Its verified original_bound records determinant 23725150497409,
energy grid 1 and lower 3. The existing exact ceil-root certificate
therefore gives Delta<=3. The proposed cap is 8. Equation (8) yields

    rho_beta,2 >= (8/6)^16=(4/3)^16>1                (11)

for EVERY intrinsic quadratic direction. No new determinant or row
score was evaluated to derive this implication. The source logic and
stored bound were inspected read-only. The native producer can still
be mathematically correct, but improved coefficient reduction cannot
find a passing direction in this bank at that cap. The SVP interval
remains unresolved; refusal of the certificate family is not a new
lower bound on the actual minimum.

The exact saved source is
[case 1](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json), bound by its
[independent PASS](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/independent_results.json).
The original supplier's
[initialization](unary-trace-square-acquisition/solver.py:73) records
the exact rounded determinant bound before coefficient reduction or
row testing. The new source review and this symbolic preflight do not
replay that supplier or checker.

The peer independently derived the square/quartic preflight while
statically reviewing the unexecuted native proposal. The parent
independently confirmed (8), read the saved determinant provenance,
and proposed the general even dyadic span proved above. The peer and
parent also independently obtained the inert odd-residue completion
for powers of two. The parent and proof auditor completed full saved-text
reviews of the local spans, fractional-source localization, odd-residue
arguments, constants, cutoffs and saved provenance. No candidate
arithmetic, historical executable, native call,
seal or frozen-file edit occurred.
