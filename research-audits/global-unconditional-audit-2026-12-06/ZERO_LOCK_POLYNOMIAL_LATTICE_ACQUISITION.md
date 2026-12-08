# Conditioning on zero aggregates and acquiring small polynomial relations

These are unconditional operations on a written, exactly contracted
polynomial bank. They can acquire equations without first putting every
eligible integer profile on a boundary. No theorem guarantees a useful
equation on every marked lattice input.

The repository already uses integral evaluation and polynomial lattices:
[TRACE_BOUND_EXACT_SVP](../../TRACE_BOUND_EXACT_SVP.md) acquires a common
vanishing polynomial by a canonical-filtration/evaluation argument, and
[RELATIVE_PRODUCT_VALUE_LIFT](../../RELATIVE_PRODUCT_VALUE_LIFT.md) adapts
that argument to affine value ideals. The present operation instead uses
the acquired compact dual Gram and ordinary exact Gram-LLL. Its basis
primitives are not a new general short-polynomial theorem.

## Exact zero-lock and its small Gram

Let v be the degree-K feature vector, and let H be a positive reference
Gram on its declared active support. Its diagonal on candidate words is
at most A^K, with A>0: A=B for the homogeneous q reference, and
A=B+lambda for Q=q+lambda*t^2 at t=1. A homogeneous cap B=0 is excluded
directly for nonzero vectors. Write F=C^T v and Gamma=C^T H^(-1) C.

For known integer centers c_i and integer-valued W_i, put
D_i=W_i-c_i*t^K and S_c=sum_i D_i^2. The centered columns are acquired
from W_i and t^K. At any PSD lift X,

    Tr(sum_i D_i D_i^T X)=0  iff  X D_i=0 for all i.

Thus imposing the single observable S_c=0 retains all individual
equations. A fixed center is essential here: a center depending on an
unknown minimum has not been acquired merely by writing this identity.

If independent known-zero columns are D=C U, exact conditioning gives

    Gamma_cond=Gamma-Gamma U(U^T Gamma U)^(-1)U^T Gamma.      (1)

The same formula with an exact rank-selected pseudoinverse handles
redundant declarations. It is the dual metric of the restriction of H
to ker(D^T), so the active dimension drops by rank(D). Only already
acquired small matrices are used. The original reference diagonal is
unchanged on every actual candidate satisfying the equations.

This allows sequential low-dimensional profile queries to retain many
ALREADY CERTIFIED centers/equations without assigning a new integer
coordinate to each. It does not show that the next center is correct,
that a relaxed profile lifts to a word, or that all failed center branches
can be explored within the desired bound.

For clarity, normalize the constant moment to one and write w for the
linear W moments and M for their second-moment matrix. PSD gives

    S_c=Tr(M-w*w^T)+||w-c||^2,   M-w*w^T>=0.              (2)

An integer mean w=c therefore does not imply S_c=0; the variance may be
positive. For example the PSD matrix [[1,1],[1,3]] has integer first
and second moments, but S_1=2. It is a genuine mixture of evaluations
W=0,2,5 with weights 3/5,1/3,1/15. This illustrates the distinction even
before the additional Veronese/lattice-lifting problem.

The reference bound S_c<=L*A^K follows from the small condition
Gamma_D<=L*I. If L*A^K<1, integrality forces all D_i=0. For this
unweighted norm bound alone, L>=max_i (Gamma_D)_ii, so it gives no
vanishing certificate that the individual column tests could not give.
Extra arithmetic, divisibility, or profile constraints may improve a
joint aggregate test; they need their own proof and acquisition cost.

## The actual polynomial image lattice

Start with integral combinations of the written integer-valued columns.
Quotient their exact rational polynomial identities, obtained from
ker(Gamma), by integer normal forms. The result is a fixed rank-rho
image lattice Lambda with a rational positive Gram G_Lambda and integral
lifts to the original column list. Taking an arbitrary independent subset
can lose index and is not the same operation.

Do not saturate Lambda arbitrarily in its rational polynomial span:
dividing an integer-valued polynomial by an integer can destroy its value
integrality. Later saturation of a CERTIFIED ZERO sublattice inside
Lambda is sound, since a nonzero integer multiple vanishing implies
the original value vanishes as well.

For P in Lambda, exact Cauchy gives |P(x)|^2<=kappa*A^K, where kappa is
its acquired squared dual norm. The strict rational test

    kappa*A^K<1                                           (3)

therefore proves P(x)=0 for every candidate. The polynomial is nonzero
when its class in the current quotient has positive norm. This is a
relation certificate; it is an emptiness certificate only after valid
readout or a contradictory nonzero constant is forced to vanish.

For a rank-r positive image-lattice Gram S, exact 3/4-LLL guarantees

    kappa_first <= 2^((r-1)/2) det(S)^(1/r).

Consequently

    2^(r(r-1)/2) det(S) A^(Kr)<1                          (4)

is a sufficient input-only determinant criterion. Individual returned
norms can be checked even when (4) fails. All numerical K, rational
output bits, image normal forms and Gram-LLL work are charged.

## Repeated quotient-LLL with a uniform height bound

Put T=A^(-K). Keep the original Lambda basis and Gram fixed. Maintain
a primitive known-zero sublattice M with an ordered basis d_1,...,d_j
whose Gram--Schmidt squared lengths in that ORIGINAL metric are all
strictly below T. Initially M=0.

Complete M to an integer basis of Lambda using exact normal forms.
Formula (1) gives the positive Gram of the projected image Lambda/M.
Gram-LLL there either supplies a nonzero quotient vector of squared
norm below T, or the chosen test declines. The latter is not a proof
that no such vector or useful relation exists.

Make a successful quotient vector primitive by dividing the gcd of its
integer quotient coordinates. Its projected norm cannot increase.
Lift it integrally to Lambda. Subtract nearest integer multiples of
d_j,...,d_1 in that order. These subtractions preserve its quotient
class and its candidate values, while making every new Gram--Schmidt
coefficient have absolute value at most 1/2. The resulting d_(j+1)
satisfies

    ||d_(j+1)||_original^2 < (1+j/4)*T.                   (5)

Its projected polynomial differs from its integral lift only by rational
combinations of known-zero polynomials. Its value on candidates is
therefore still an integer. Test (3) certifies its vanishing. Primitivity
in Lambda/M makes the enlarged zero sublattice primitive in Lambda.
Thus the induction, including the strict Gram--Schmidt bound, continues.

This construction prevents an accumulating height exponent. In the
fixed original coefficient coordinates, the smallest eigenvalue of
G_Lambda and (5) bound every coefficient of every d_i. A rational lower
bound for that eigenvalue follows from the determinant and an upper
bound for the largest eigenvalue. Its logarithmic height is polynomial
in rho and the original Gram height. Hence all zero-basis coefficients
have polynomial bit length in rho, the original Gram and |log(T)|.
Recompute each completion and quotient Gram from these bounded original
rows. Standard exact normal forms, rational matrix arithmetic and LLL
then have a common polynomial bit bound. At most rho successful rounds
are possible. No unbounded chain of newly chosen coefficient charts is
used.

This closure can certify more than the span of the original short
vectors. For the exact Gram

    S=[[9/10,9/20],[9/20,11/10]],   T=1,

every vector with nonzero second coefficient has squared norm at least
11/10: complete the square as
(9/10)(z1+z2/2)^2+(7/8)z2^2. Only the first ray is below one. Once it
is certified zero, the second projected norm is 7/8<1 and is also
certified zero. This is an algebraic control, not a benchmark or a claim
that a hard lattice is solved by this Gram.

The final relation space can be passed to the priced slope/product
selector. Useful relation capture and readout are still not automatic.

## Exact limits of some reference choices

These are statements about the unconditioned reference. After a zero-lock,
an evaluation witness must also satisfy the known-zero relations before
it can provide the same obstruction.

For the single unshifted rank-one norm ray P0^s, no reference Gram
representing q^(ns) can make its strict test succeed when
B>=g=(det G)^(1/n). A REAL balanced-embedding vector exists with q=g
and |P0|=1. Evaluation Cauchy therefore forces kappa*g^(ns)>=1.
Tensoring this ray and changing its Gram cannot bypass that evaluation
obstruction. It does not cover translated or varying-map cancellations.

More generally, if a rank-r bank admits r real through-B points whose
integer evaluation profiles span Q^r, every integer-combination
polynomial satisfying (3) is zero: it vanishes at all r points by
integrality and hence has zero coefficient class. This is a checkable
bank-specific obstruction when such a frame is supplied, not a universal
lower bound.

For integral unimodular G and a coefficientwise-integral homogeneous
degree-K polynomial, K!*kappa_canonical is a positive integer. This
follows from the ordered-tensor contraction with integral G^(-1).
A proven coefficient denominator D changes the bound to
kappa_canonical>=1/(K!*D^2). On the supported global-circle subspace
this gives 1/[2^K((K/2)!)^2 D^2]. Mere integer-valuedness does not justify
taking D=1. These arithmetic preflights depend on degree and reference;
raising the degree or changing the declared bank can escape them.
In particular these denominator preflights concern a globally nonzero
polynomial in the original metric. They are not lower bounds for a later
Schur-projected norm, which can be much smaller; conditional integrality
of candidate values does not restore the original coefficient-denominator
argument.

No finite computation or frozen experiment was run for this note.
