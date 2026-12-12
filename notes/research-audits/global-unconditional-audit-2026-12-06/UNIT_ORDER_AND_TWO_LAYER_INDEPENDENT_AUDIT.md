# Independent audit of unit-order modules and two dyadic layers

The complete saved proofs in
[DYADIC_UNIT_ORDER_VALUE_MODULES](DYADIC_UNIT_ORDER_VALUE_MODULES.md)
and [DYADIC_TWO_LAYER_NORM_LINEARIZATION](DYADIC_TWO_LAYER_NORM_LINEARIZATION.md)
check. The first theorem concerns units of a TESTED full multiplicative
order. The second concerns low-precision images of written raw norm
polynomials. Neither acquires a covering of arbitrary nonunit images or
guarantees a successful SVP certificate. No numerical run was performed.

## Unit-order generation and exact module closure

Let B/A be the stated dyadic cyclotomic local extension, of degree e,
with uniformizers pi and rho. Let Lambda be a full B-order in B^t,
containing the all-one vector and closed under coordinatewise products.
An element whose coordinates are all units has an inverse in Lambda:
its characteristic polynomial product_i(T-x_i) has integral coefficients
and unit constant term, and expresses x^(-1) as a B-polynomial in x.
Since the residue field of B is F_2,

    Lambda^* = 1+J_1,    J_j=Lambda intersection pi^j B^t.

Each J_j/J_(j+1) has F_2-dimension at most t. Multiplying two terms
from J_j contributes an element of J_(2j), contained in J_(j+1) for
j>=1. Therefore lifts 1+a of additive quotient generators cancel
successive digits multiplicatively. The layers 1<=j<eT suffice for
all coordinate norm tuples modulo rho^T: their remaining coordinate
error is in pi^(eT)B^t=rho^T B^t, and the norm is integral polynomial
arithmetic. No norm-group enumeration is needed.

The stated Smith formula for J_j is also valid: if
Lambda=U diag(pi^b_i)B^t with U in GL_t(B), then U preserves every
pi^j B^t. Thus J_j=U diag(pi^max(b_i,j))B^t, and quotient bases are
acquired in fixed original coordinates. This controls heights without
repeated uncontrolled basis-growth recurrences.

For raw monomial features in the coordinate norms and their conjugates,
evaluation is multiplicative. Starting with the all-one row and closing
under Hadamard multiplication by generator value vectors therefore
gives exactly the span of all unit-group values modulo rho^T. Every
generator vector has unit entries. A stable finite submodule is stable
under its inverse action as well, since the diagonal action is injective
and hence bijective on that finite submodule. Equivalently, sufficiently
large positive powers already realize every inverse in the finite group.

The ambient module (A/rho^T)^P has length PT, so at most PT strict
enlargements occur. All module operations, finite-precision field norms,
and generator acquisition have polynomial dependence on e,t,P,T and
written heights. The argument includes torsion; vector-space rank alone
would not suffice. Rational mixtures are applied after acquiring the raw
value module and need not be multiplicative themselves.

## Full unit-stratum saturation and the height bound

Acquire h such that pi^h B^t is contained in Lambda, increasing it to
h>2e. Its numerical value is bounded by the valuations of the written
module minors and hence polynomially in their bit heights. Exact
principal-unit norm surjectivity gives

    N(1+pi^h B)=1+rho^c A,
    c=2 log_2(e)+floor(h/e).

Thus the actual unit norm image contains the full product
(1+rho^c A)^t. This is a statement about independent coordinate values,
not merely their separate projections.

For all monomials Z^a bar(Z)^b of total degree at most D, substitute
Z_i=1+rho^c(s_i+i u_i). The map from the 2t ordinary variables to
(Z,bar Z) is invertible over Q_2(i). The degree-D Newton simplex
therefore supplies a nonsingular square evaluation matrix E of size
binomial(D+2t,2t). Its rows belong to the actual local value module by
the preceding norm-image theorem. Computing individual norm preimages
is unnecessary and is not an unpriced subroutine.

Writing b=v_rho(det E), the adjugate identity gives
rho^b A^P subset rowspan(E) subset M. Consequently precision T=b+1
recovers the entire module, by lifting the residue module and adjoining
rho^T A^P. The matrix entries have bit height O(D(c+log(D+1))), up to
fixed arithmetic constants; determinant heights add only a polynomial
factor in P. Thus the numerical precision is QP in the declared
structural parameters times a fixed polynomial in original heights.
The finite-module algorithm is polynomial in that precision. This
establishes QP(n)*poly(original bits) for polylogarithmic t and numerical
D and bank size at most QP(n), without assuming small saturation depth.

Applying any written rational coefficient map to this exact VALUE
module, then quotienting dependencies and taking the local dual, handles
arbitrary divided mixtures in the requested span. The order/unit
hypotheses remain essential. In particular pi^(-1)J_1 need not be an
order, and shifting general words into units changes their observables.

## The norm ring isomorphism at precision two

For e>=2, write N(x+T y)=sum_j A_j(x,y)T^j. The integral trace/adjugate
identity gives e | j A_j coefficientwise. As e is dyadic, every mixed
coefficient 0<j<e is divisible by 2. Hence

    N(x+y)=N(x)+N(y) modulo 2A=rho^2 A.

Together with exact multiplicativity, N(1)=1 and N(pi)=rho, this induces
a ring map B/pi^2 B -> A/rho^2 A. Independence of the lift follows
because N(pi^2 B) is contained in rho^2 A and the map is additive there.
The images of 1 and pi generate the four-element target, so this is
an isomorphism. When e=1 it is simply the identity. The valuation check
N(2)-2=2^e-2 has rho-valuation exactly two for e>=2, so the universal
additive precision cannot be increased by the same assertion.

An integral linear bank on a free local module of rank R consequently
has exact joint image C(A/rho^2)^R, with coefficients obtained by this
ring isomorphism. This uses one common input vector for every column;
it is not a product of independently attainable scalar images. For
individually ideal-normalized linear rays, any remaining multiplier
is a known LOCAL A_(rho)-unit and is applied to the corresponding row.
It need not be a global Gaussian unit.

## Sparse generators at both precisions

At the first layer, choose r<=R independent columns in the transposed
F_2 coefficient matrix. Express every other column in them. The resulting
fundamental dependency rows generate the full relation kernel and have
support at most r+1<=R+1. Zero columns give support-one relations. This
is uniform acquisition; it uses no sampling-success assumption.

The precision-two extension also checks, with torsion explicitly retained.
Let M be the module generated by the P columns in (A/rho^2)^R. A submodule
of this free module over a chain ring has at most R generators. Nakayama's
lemma shows that a minimal generating subset of the ORIGINAL columns
has h<=R members; repeated exact membership deletion acquires such a
subset. Expressing each unselected column in them gives a kernel row
supported on at most h+1 positions. The remaining kernel among selected
columns is acquired by Smith/Howell arithmetic and has support at most h.
These two lists generate the complete kernel by eliminating unselected
coordinates first. They are a sparse generating list, not matroid circuits
over a ring with zero divisors.

The ring map also reduces any written raw norm polynomial bank at this
precision to polynomial evaluation on the 4^R points of (A/rho^2)^R.
This is QP for polylogarithmic R, with written evaluation cost charged.
Extra primitive product divisors or subsequent divided mixtures may
require higher raw precision and are not covered automatically.

The root and peer derived the two constructions. This audit independently
checks their complete saved statements, including precision-two torsion
generators, exact local-image witnesses for the determinant bound, and
all scope and height qualifications.
