# Complete divisors of nonholomorphic relative-norm rays

This extends the arithmetic input to
[global-ball powered acquisition](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md).
For a written bank of E-polynomials in z and conjugate(z), it acquires
the FULL Gaussian value divisor of the norm of every subsequent
E-linear combination. First-value and Hermitian pair-value modules are
acquired once. No high-precision dyadic enumeration or factorization
of a large evaluated norm is needed.

This concerns sums BEFORE the final relative norm, including
nonholomorphic source dependence. It is not the Gaussian value module
of sums of already-taken norms, and supplies no uniform successful
certificate or geometric-margin theorem. No experiment or historical
verifier was run.

## Explicit real-subfield restriction

Let E=Q(zeta_(4e)), A=Z[i], and F=E+, with e a power of two. Put
s=zeta+zeta^-1. Then

    O_F=Z[s]=Z*1 + sum_(j=1)^(e-1) Z*(zeta^j+zeta^-j),
    O_E=O_F direct_sum zeta O_F.

Indeed zeta^2-s*zeta+1=0 gives O_E=Z[s]+zeta Z[s]. The summands are
independent over F, and conjugation invariance forces the zeta
coefficient of an element of O_E to vanish. This proves O_F=Z[s].
The b_j=zeta^j+zeta^-j are monic degree-j integral polynomials in s.
Multiplication uses b_j b_k=b_(j+k)+b_|j-k|, with recurrence symbol
b_0=2, b_e=0, b_(e+t)=-b_(e-t); the actual first basis vector is 1.
Its trace Gram is e*diag(1,2,...,2), and its discriminant is
e(2e)^(e-1). The e=1 case is ordinary integer arithmetic. Hence the
maximal order, primitive element, structural constants and their bit
bounds are explicit for the credited
[pseudo-HNF interface](RELATIVE_DESCENT_COMPUTATION_AUDIT.md).

Restrict any nonfree O_E-module L of rank R to its projective O_F-module
of rank 2R and acquire a pseudo-basis. Its E-valued basis elements v_a
need not be real: for F-coordinates Y_a,
z=sum_a v_a Y_a and conjugate(z)=sum_a conjugate(v_a) Y_a. Thus a
degree-K polynomial in z,conjugate(z) becomes an ordinary E-coefficient
polynomial of the SAME degree in 2R F-variables. Splitting coefficients
in the basis 1,zeta gives two ordinary F-polynomials. No source
conjugate is silently made independent of its original variable.

## Two modules for the entire bank

Supply f_1,...,f_P of total degree at most K. Apply the
[q-ordering theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md), using the
explicit F preprocessing above, to both F-coordinate parts of each
f_i. This acquires their joint O_F-value module W_1. Also acquire W_2
for both F-coordinate parts of all f_i conjugate(f_j). Their degree
is at most 2K. The source is the SAME restricted module in both calls.

For any later c in E^P let f_c=sum_i c_i f_i. Images of W_1,W_2 give

    J=ideal_(O_E){f_c(x):x in L},
    K_c=ideal_(O_F){f_c(x) conjugate(f_c(x)):x in L}.      (1)

For J take the O_E-span of the E-valued F-linear image. The Hermitian
sum sum_(i,j) c_i conjugate(c_j) f_i conjugate(f_j) is identically in
F, so its zeta coordinate vanishes; its first coordinate gives K_c.
This retains correlations among all columns, unlike taking separate
scalar value ideals. If J=0, handle the polynomial as an identity.

For a nonidentity put

    I=Norm_(E/Q(i))(J),
    M=Norm_(F/Q)(K_c),
    D=M / Norm_(Q(i)/Q)(I).                             (2)

These are ideal norms, with M the positive generator of a rational
fractional ideal. A Gaussian generator gamma_I of I is acquired by
normal forms. It is always a SOUND divisor of every N_(E/Q(i))(f_c(x)),
because each local valuation of f_c(x) is at least that of J.

Since f_c conjugate(f_c) is an ordinary F-polynomial on the restricted
module, F-source CRT proves that M is the gcd of the rational numbers
|N_(E/Q(i))(f_c(x))|^2. Consequently D is a POSITIVE INTEGER: it is the
gcd of the squared absolute values after division by gamma_I. This is
valid with fractional input coefficients and ideals as well.

## Exact Gaussian divisor from the two ideal images

At a rational prime ell=1 mod4, the two Gaussian primes are distinct.
Every F-prime Q over ell splits in E=F(i), and exactly one E-prime over
Q lies over either chosen Gaussian prime. For that chosen prime, F-source
CRT can attain the separate minima at all Q simultaneously. Thus the
baseline I has the EXACT valuation at both split Gaussian primes.
The two global attaining words need not be the same.

At two there is only one E-prime, so the baseline is also exact. At an
inert Gaussian prime ell=3 mod4, the exponent of ell in the squared
absolute norm of a Gaussian number is twice its Gaussian valuation.
The full Gaussian value divisor therefore has exponent v_ell(M)/2,
whereas the baseline contributes v_ell(Norm(I))/2. Thus its generator is

    gamma = gamma_I * product_(ell=3 mod4) ell^(v_ell(D)/2). (3)

The displayed exponents are nonnegative integers. Extra split-prime
factors of D must be discarded; D is not generally a square. The next
section makes (3) deterministic without large integer factorization.

## Only small primes can contribute

Fix an F-prime Q with residue size q. If E/F is nonsplit there, local
norm valuation is a fixed positive multiple of the valuation at its
single E-prime. Taking minima commutes with this multiplication, so
the local contribution to D is zero, including the ramified dyadic case.

If Q splits, the two components of f_c are ordinary polynomials
phi,psi over the local F-field in 2R variables, each of degree at most
K. Remove their separate coefficient contents a,b. Gauss's lemma says
their product has coefficient content a+b: its normalized reduction is
the product of two nonzero polynomials. For q>2K that product has a
nonzero value over the residue field, since its total degree is less
than q. Thus one source attains BOTH coefficient minima simultaneously;
both individual value minima equal those contents, and the D contribution
again vanishes. Extra individual fixed divisors cannot upset this
argument, because the simultaneous unit evaluation excludes them.

More quantitatively, at every split Q the nonnegative discrepancy

    Delta_Q=min v_Q(phi*psi)-min v_Q(phi)-min v_Q(psi)

is at most w_q(2K), by the q-ordering coefficient/value sandwich for the
product. Hence D is supported at rational primes ell<=2K and

    v_ell(D)<=e*w_ell(2K),   D divides ((2K)!)^e.         (4)

The bound follows by summing residue-degree-weighted discrepancies,
using sum_(Q above ell) f_Q<=e. In particular its bit length after
baseline normalization is independent of original coefficient height.

For an inert Gaussian ell to contribute, E/F must split at some Q
over it. Then F_Q contains a square root of -1, forcing its residue
degree over ell to be even. Thus q>=ell^2, and only ell^2<=2K need be
examined in (3). Enumerate these small primes, compute their valuations
in the acquired integer D, and discard all split-Gaussian contributions.
Neither complete factorization of D nor a quantum factoring oracle is
required. For K=0 there is no correction.

## Cost, mixtures, and geometric domain

The two acquisitions use at most binomial(2R+K,2R) and
binomial(2R+2K,2R) local evaluations per prime, with respectively 2P
and 2P^2 F-valued columns. Their exact dependencies are quotiented.
The q-ordering theorem supplies fixed-polynomial dependence on original
height, including nonfree source/target ideals, raw denominators and
normal-form outputs. Per later coefficient vector c, (1)--(3) require
only linear images, ideal norms and bounded-small-prime valuations;
their written and expanded output bits remain charged. Thus R polylog
and numerical K,P at most quasipolynomial give QP(n)*poly(original bits).

The original metric and real candidate ball are unchanged. Restriction
to F is an arithmetic coordinate change; it does not replace the source
by independent conjugate copies or assert a new metric isometry. The
exact divisor may be used with the existing nonholomorphic global-ball
moment kernel for the SAME original polynomial and domain. An acquired
affine coset is also allowed by substituting its constant shift first;
all integrality conclusions then retain that branch assumption.

This closes the generic norm-ray normalization requirement for these
nonholomorphic local polynomials, uniformly over later c. It does not
make the objective in c convex, acquire the Gaussian value lattice of
post-norm mixtures, or guarantee a useful zero set or passing metric
bound. Those are distinct selection/readout obligations.

## Two symbolic checks of the correction

These are hand-checked identities, not executed experiments.

Take E=Q(zeta_8), F=Q(sqrt(2)), r=sqrt(2), L=O_E, t=x+conjugate(x),
and

    f(x)=2-i*r+2*i*r*t^8.

At the dyadic prime P of E, v_P(2)=4 and v_P(r)=2. Since 2t^8-1 is a
unit, every f(x)=2+i*r*(2t^8-1) has valuation exactly two. Moreover
f(0)=2-i*r, f(1)=2+511*i*r, and their difference is 512*i*r.
Their common ideal has no odd-prime factor, so J=P^2 and the baseline
I=Norm_(E/A)(J) is (2).

At three, F has residue field F_9 and E/F splits, with i*r reducing
to +1 or -1. The two reductions of f are t^8 and 1-t^8 in some order.
Their product vanishes for every t in F_9. Thus f conjugate(f) is
divisible by the F-prime of norm nine, so the squared absolute Gaussian
norm is divisible by nine and every Gaussian norm value is divisible
by three. It is also divisible by two. Finally N_(E/A)(f(0))=6.
The FULL Gaussian norm-value ideal is therefore (6), strictly larger
in valuation than the baseline (2). Here M=36 and D=9; (3) supplies
the missing inert factor three.

For the necessary split-prime filter, take E=A=Q(i), F=Q, L=Z[i],
t=z+conjugate(z), and

    f(z)=2-i+2*i*t^4.

The values f(0)=2-i and f(1)=2+31i differ by 32i and have Gaussian gcd
one. Hence J=I=(1), and since the relative norm is the identity the
full Gaussian value divisor is one. But

    |f|^2=5-4t^4+4t^8

is divisible by five for every integer t, while at t=0 it equals five.
Therefore M=D=5. This split rational prime must be discarded; applying
a square-root correction to all of D would be invalid.

The root and peer independently derived the normalization and small-prime
repair. Root full-read the saved theorem. The proof auditor's
[complete saved-text review](NONHOLOMORPHIC_AND_GALOIS_BLOCK_VALUE_AUDIT.md)
accepts the arithmetic, preprocessing, bounds, cost and both symbolic
examples. No run is claimed.
