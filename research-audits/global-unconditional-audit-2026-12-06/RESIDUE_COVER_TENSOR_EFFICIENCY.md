# Exact arithmetic efficiency and tensor amplification of residue covers

Complete binary product normalization is now available from the
[projective-tree theorem](GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md).
This note gives a sharp per-degree dyadic bound, an explicit sequence
attaining it, and the exact geometric quantity which same-variable
tensor amplification must overcome. These are constructive operations
and quantitative criteria, not a uniform capture assumption.
No numerical experiment or prior executable is run.

## Sharp dyadic efficiency on primitive binary words

Let B be a DVR with residue size q, uniformizer pi, and let ell be a
primitive binary B-linear form. Haar measure on B^2, conditioned on the
source vector being primitive, is GL_2(B)-invariant. Therefore

    Pr(v_pi(ell(x))>=j | x primitive)
      = q^(1-j)/(q+1),                       j>=1,
    E[v_pi(ell(x)) | x primitive] = q/(q^2-1).

For a product of primitive forms with positive weights totaling K,
linearity of expectation gives mean valuation Kq/(q^2-1). The valuation
function is not almost surely constant: it is unbounded on positive-
measure neighborhoods of any factor's projective kernel. Its minimum d
is therefore STRICTLY smaller than that mean. In the dyadic case q=2,

    d < 2K/3,        d <= floor((2K-1)/3).                  (1)

The inequality applies after removing individual image-ideal contents.
It concerns only the residual dyadic product divisor. It does not bound
odd-prime content, arbitrary sums, joint divided mixtures, or geometry.
The bound also includes repeated factors and arbitrary positive weights.

## Explicit optimal-depth projective covers

Use the digit representatives

    R_b={sum_(j=0)^(b-1) epsilon_j pi^j : epsilon_j in {0,1}}.

The product

    F_b(x,y)=product_(a in R_b)(y-a x)
             * product_(a in R_(b-1))(x-pi a y)             (2)

contains K_b=3*2^(b-1) primitive factors. For a primitive word with x
a unit, the first product has at least 2^(b-j) vanishing factors at
depth j, 1<=j<=b, and the second product consists of units. The total
valuation is at least 2^b-1. If x is not a unit, then y is a unit; the
second chart gives the same sum, including its initial common pi.

The word (1,pi^b) attains this valuation exactly: in the first chart its
distance from zero has valuation b and all other distances are fixed
by their first differing digit. Consequently

    d_b=2^b-1=(2/3)K_b-1,                                 (3)

attaining (1). This is an explicit product with an exact calibration,
not an enumeration of source words. Degree, factor count and coefficient
output cost are charged: they are QP when b is polylogarithmic in the
conductor. The projective tree can instead normalize any sparse chosen
factor set in polynomial time in its distinct support and binary weights.

## Exact capacity and a complete amplification criterion

Let E/Q(i) have degree e and dyadic residue field F_2. Let f be a
degree-K local holomorphic product on E^R, and suppose rho^d is a proved
value divisor of N_(E/Q(i))(f). Individual image contents or additional
odd divisors may be included as a larger known Gaussian divisor g;
below write |g|^2, with the dyadic-only case |g|^2=2^d.

At each relative complex embedding sigma, let H_sigma be its positive
Hermitian metric and define the sharp local constant

    C_sigma=max_(h_sigma(z)=1) |sigma(f)(z)|^2.

The actual real physical metric is q=(1/e)sum_sigma h_sigma. Independent
embedding coordinates and AM--GM show that the EXACT whole-ball maximum
for P=N(f)/g at cap B is

    Theta = B^(Ke) product_sigma C_sigma / |g|^2.           (4)

Equality is attained by maximizing each local direction and giving every
embedding energy B. Thus this statement concerns the whole real ball,
not a promise about its integral points.

For the s-th power, exact local Fock reacquisition and sphere integration
give, with D_(Ks,R)=binomial(Ks+R-1,Ks),

    Theta^s <= kappa_s B^(Kse)
             <= D_(Ks,R)^e Theta^s.                       (5)

The upper bound supplies a strict integer vanishing certificate whenever
the right side is below one. If Theta<=1-delta, delta>0, the already
proved [tensor-power amplification theorem](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md)
prices a sufficient numerical s. In rank two, it suffices to choose s
so that s*(-log Theta)>e*log(Ks+1); a bound of order
(e/delta)*log(2+Ke/delta) works up to an absolute constant.

If Theta>=1, no sharp whole-ball argument on powers of THIS ray can
pass the strict threshold. This does not exclude different products,
arithmetic conditioning, sparse mixtures, or a new corrected reference.
If Theta<1 but the margin is extremely small, its acquisition/precision
and the numerical tensor exponent must be charged.

Equation (4) is not an unpriced algebraic-product oracle. A usable
certificate may supply rational-field upper bounds c with
sigma(c)>=C_sigma and contract their exact field norm. Local algebraic
optimization and outward approximation can acquire such bounds in fixed
local rank, with margin and coefficient heights priced as in the prior
pointwise-product notes. An existence claim Theta<1 alone is not a
completed input-only acquisition algorithm.

## A divisor-changing Gaussian metric beyond the six-factor family

Take H=[[8,3+3i],[3-3i,8]], cap B=8, and f=xy(x+y). Its exact value
divisor is rho, by the primitive three-class argument. This example
requires neither the D4 metric nor a six-factor product.

For H_t=[[1,t(1+i)/2],[t(1-i)/2,1]], put
a=(1-t^2/2)^(-1). Exact degree-three contraction gives

    kappa_Ht(f)=(a^3/3)(2-2t+2t^2-t^3/2).

To derive it, the inverse covariance has diagonal a and off-diagonal
c=-at(1-i)/2. The two diagonal cubic monomial pairings are
(a^3+2a|c|^2)/3, and their cross pairing is
(2a^2 c+c|c|^2)/3. Sum the two diagonals and twice the real cross
pairing. At t=3/4 the resulting scores are

    raw: 46336/36501 > 1,
    divided by rho: 23168/36501 < 1.

These are the LOCAL Gaussian case E=Q(i). For the relative norm of the
same cubic over degree e, the scores are r^e and r^e/2, where
r=46336/36501; this cubic is not asserted to pass at every conductor.
This example is separate from the uniform degree-768 Gaussian-metric
product cover.

Thus the acquired arithmetic division changes acceptance. The three
kernel lines x=0, y=0, x+y=0 have exact canonical scalar minima 8,8,10,
respectively, and the original basis gives the upper witness eight.

There is also an isolated-minimum version:

    H_iso=[[800,300+300i],[300-300i,801]].

The unperturbed 100H has only the two coordinate minimum lines: the
Schur pivot is 23/4 for H, so a second coefficient of squared modulus
at least two is already too long, and nearest-Gaussian completion for
a unit second coefficient is uniquely the zero first coefficient.
Adding |y|^2 leaves only y=0 at minimum 800.

Since (H/8)^(-1) has second diagonal 32/23,

    H/8 <= H_iso/800 <= (576/575)(H/8).

The isolated raw cubic score therefore lies between
(46336/36501)(575/576)^3 and 46336/36501. The former exceeds one
(use 46336/36501>5/4 and (575/576)^3>191/192), while half the latter
is below one. The same residue divisor changes acceptance even after
isolation. This is an exact analytic control; no numerical run or
uniform arbitrary-metric claim is made.

## Exact arithmetic survives verified sketching

For a written product bank, acquire its exact compact Gram and physical
identity quotient. JL/subspace embeddings may then preserve every
contraction on a prescribed union of sparse support spaces, with sketch
dimension controlled by support size and log(bank size), rather than the
ambient symmetric-tensor dimension. The previous recursive tensor-JL
construction supplies the priced route; no ambient-dimension obstruction
is inferred here.

Candidates remain exact integer/Gaussian combinations of the original
columns, with their image-ideal, projective-tree or joint-value-module
divisor certificates. A sketch never supplies integer-valuedness by
itself. Relative norm error epsilon can be handled by the conservative
upper bound estimated_norm/(1-epsilon), and the final compact exact
contraction verifies acceptance. These checks prevent false positives.
Uniform success still requires a successful sparse dictionary and
margin, not merely a near-isometry for a supplied model.

Root independently read the full note, including the exact cubic
contraction and isolated-minimum example, and confirmed these formulas.
No numerical run was used in this review.
