# All-precision joint norm modules on multiplicative unit strata

For an acquired unital B-order in B^t, its full joint norm module on the
UNIT stratum is acquired in polynomial output precision. A determinant
bound then gives its complete integer-valued polynomial lattice,
including divided mixtures. The finite unit group may be exponentially
large; its value module is compressed throughout.

The order property is tested. Nonunit strata and arbitrary linear images
are separate. This is a local acquisition theorem, not universal SVP
certificate coverage.

## Input and unit filtration

Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), and e dyadic.
Give a full B-lattice Lambda subset B^t containing the all-one vector
and closed under coordinatewise products. These conditions are checked
on a written basis. Local normal forms and original heights are charged.
Define J_j=Lambda intersection pi^j B^t for j>=1.

An element x of Lambda is a unit exactly when all coordinates are
B-units. For the converse, product_i(T-x_i) has coefficients in B and
unit constant term, so it expresses x^(-1) as a B-polynomial in x.
Since the residue field is F_2,

    Lambda^* = 1+J_1.                              (1)

Each J_j/J_(j+1) embeds in pi^j B^t/pi^(j+1) B^t, hence is an F_2
vector space of dimension at most t. Products of two J_j elements lie
in J_(j+1). Consequently

    (1+J_j)/(1+J_(j+1)) = J_j/J_(j+1)              (2)

under x -> 1+x. Lifts 1+b of additive quotient bases, 1<=j<eT,
generate Lambda^* modulo 1+J_(eT). At most etT generators are used.

A local Smith presentation Lambda=U diag(pi^b_i)B^t gives

    J_j=U diag(pi^max(b_i,j))B^t.

The classes pi^j Ue_i with b_i<=j form the quotient basis. Thus each
layer is acquired in polynomial bit time, including large conductor
exponents. Coordinate congruence modulo pi^(eT)=rho^T preserves every
integral relative norm modulo rho^T. The norms of these generators
therefore generate the ENTIRE joint norm-unit group at that precision.

## Module closure replaces group enumeration

Take P written monomial features

    m_nu(Z,bar Z)=product_i Z_i^(a_(nu,i)) bar(Z_i)^(b_(nu,i)).

Their value vector is multiplicative:

    v(zz')=v(z) Hadamard v(z').                    (3)

Start with the all-one row. For every norm-group generator g, close
the row module under multiplication by v(g), using exact module normal
forms over A/rho^T. The ambient module has residue-field length PT,
so at most PT strict enlargements occur; at most P row generators need
be retained. At stabilization the module contains every nonnegative
product of generator vectors. The image is a finite group, so these
products include inverses. Conversely all adjoined rows are linear
combinations of actual group values. Thus the result is EXACTLY

    span_(A/rho^T) {v(N(x)): x in Lambda^*}.        (4)

This is finite-ring module equality, including torsion. Cost is
polynomial in e,t,P,T, exponent bit lengths and written input data.
Conjugate features obey (3) and are equally covered. Known rational
mixtures use raw precision T+b for denominator rho^b, still with
polynomial dependence on that precision.

## Complete value module without an unknown precision bound

Use all monomials Z^a bar(Z)^b of total degree at most D, numbering
P_0=binomial(2t+D,D). A requested polynomial bank is a rational linear
image of these features. Acquire h with pi^h B^t subset Lambda and
increase h so h>2e. Then 1+pi^h B^t subset Lambda^*. The exact unit
norm formula in
[DYADIC_TWO_NORM_COORDINATE_MODULES](DYADIC_TWO_NORM_COORDINATE_MODULES.md)
shows that its norm image contains

    (1+rho^c A)^t,       c=2 log_2(e)+floor(h/e).   (5)

Substitute Z_i=1+rho^c(s_i+i u_i). This change from (s,u) to (Z,bar Z)
is invertible over Q_2(i). Evaluate the monomials at the Newton simplex
of nonnegative integer (s,u) with total degree at most D. Its square
matrix E is nonsingular, by the invertible affine change and the
triangular monomial/binomial change. Every row belongs to the actual
local unit-norm value module by (5), without computing a norm preimage.
For b=v_rho(det E),

    rho^b A^(P_0) subset rowspan_A(E) subset M.    (6)

Entries and determinant have polynomial bit length in the structural
bank size, D,c and original heights. Compute (4) at T=b+1 and adjoin
rho^T A^(P_0); this recovers M completely. Apply the requested rational
coefficient matrix to this VALUE module, quotient exact dependencies,
and then take its local dual. This gives all integer-valued corrections
in the requested span, including rectangular coefficient maps. Divided
mixtures need not remain products.

For polylogarithmic t and numerical D and bank size QP(n), P_0 and all
structural costs are QP(n). The conductor and determinant precision
depend polynomially on original height, and the algorithm is polynomial
in that precision with a fixed exponent. Thus the full local operation
costs QP(n)*poly(original bits), without a small-depth hypothesis.

## Exact scope

The original coordinate image need not be a multiplicative order.
Nonunit strata are not silently divided into smaller orders:
pi^(-1)(Lambda intersection pi B^t) need not be a ring. A separately
acquired order containing a unit cell gives a sound superset of its
norm image, but need not give its exact joint corrections; no bounded
covering cell decomposition is acquired by the theorem above.

Replacing x by u=1+pi x guarantees a unit but changes the observables.
For e>=2, N(1)=N(-1)=1, while N((u-1)/pi) is zero at u=1 and nonzero
at u=-1. Hence N(u) alone does not determine the original norm.
Interpolation requires JOINT affine functions N(1+lambda pi x);
they are not multiplicative characters of the unit group, and (3)
does not automatically apply to them. A compact action-invariant
feature representation would be an additional theorem.

The root and proof auditor independently checked the filtration,
Hadamard closure, conductor-based Newton bound and arbitrary-precision
pricing. No complete arbitrary ramified joint-module algorithm or
global successful-certificate coverage is inferred. No numerical
experiment or frozen artifact was changed.

The complete saved proof, including its height bounds and rectangular
value-module transport, is checked in
[UNIT_ORDER_AND_TWO_LAYER_INDEPENDENT_AUDIT](UNIT_ORDER_AND_TWO_LAYER_INDEPENDENT_AUDIT.md).

The [saved independent audit](UNIT_ORDER_AND_TWO_LAYER_INDEPENDENT_AUDIT.md)
checks both the finite-precision closure and complete saturation bound.
