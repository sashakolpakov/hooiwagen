# A uniform cubic-reference limit, with mixed-product repairs retained

This narrow result explains why a single P^1(F_2)-covering cubic need not
suffice after isolation. It does not bound mixed products, corrected
pointwise references or exact same-variable power reacquisition. Those
operations already repair the example. No computation is run.

Let f be a product of one Gaussian-primitive row from each of the three
projective residue classes. Its Gaussian value ideal is exactly (rho),
rho=1-i. The residue cover gives divisibility. At a nonzero residue word
exactly one row vanishes; changing its lift by rho*w makes its valuation
exactly one. At odd Gaussian primes, the residue field has at least five
elements, so three linear kernels do not cover the plane. No additional
prime divides all values.

For H0=[[2,1+i],[1-i,2]], the six vectors

    (1,0), (0,1), (-1,1), (i,1), (-1+i,1), (-1,1+i)

all have squared norm two and represent distinct Gaussian lines. Every
homogeneous cubic satisfies the exact canonical dual-norm identity

    kappa_H0(f)=(1/12) sum_v |f(v)|^2.                     (1)

Indeed whiten H0 and normalize these vectors. Up to individual phases
and a unitary coordinate phase, they become (1,0), (0,1), and
(1,omega)/sqrt(2) for omega=1,-1,i,-i. For a cubic with coefficients a_j,
the equatorial sum kills all cross terms. The complete sum is
(3/2)sum_j |a_j|^2/binomial(3,j). Restoring norm sqrt(2) multiplies by
eight and proves (1).

A three-factor product vanishes on at most three of these six lines.
Every other displayed value is a nonzero multiple of rho, hence has
squared modulus at least two. Therefore kappa_H0(f)>=1/2, uniformly over
ALL primitive representative lifts, without bounding their heights.

Now set q_M=M q0+|y|^2 for integer M>=4. The even positive Gaussian form
q0 has minimum two. Thus q_M has minimum 2M and its only minimum line
is y=0. Nevertheless |y|^2<=q0 gives

    q_M/M <= (1+1/M)q0,
    kappa_qM(f/rho)*(2M)^3
        >= 2/(1+1/M)^3 >= 128/125 > 1.                    (2)

The second line follows by inverse-metric monotonicity on the third
symmetric tensor. Hence no choice of the three residue representatives
passes this canonical cubic test, despite the isolated minimum.
The value content of f^s is rho^s, so INHERITING the old cubic norm merely
raises the failed score to the s-th power. Equation (2) says nothing about
the newly acquired exact norm of f^s or its sharp pointwise maximum.

The [six-factor repair](MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md), the
[joint triple-divisor compiler](joint-divisor-geometry-compiler/INDEPENDENT_REVIEW.md),
and the positive [residue-cover amplification criterion](RESIDUE_COVER_TENSOR_EFFICIENCY.md)
all remain constructive alternatives. This is a scoped reason to enlarge
and reacquire the tensor bank, not a global impossibility claim.
