# Affine unit norms: a large action span and an exact scalar repair

The unit-order algorithm uses multiplicative monomial features. Affine
norms need a different argument: even one affine norm can have an
exponentially large ordinary action span, while its complete scalar
value module is cheaply acquired by its exact image. This distinguishes
an explicit linear representation from a compact tensor computation.

Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), and e>=2
dyadic. All module and image-ideal arithmetic below is acquired exactly.

## An explicit invariant span is already large

Consider f(u)=N_(B/A)(1+u) on B^*, with B^* acting by multiplication
on its argument. Over an algebraic closure the embedding coordinates
u_sigma are independent and

    f(u)=product_sigma(1+u_sigma)
        =sum_(S subset embeddings) product_(sigma in S)u_sigma.

There are 2^e distinct squarefree torus characters, all with nonzero
coefficients. The local unit group is Zariski dense in this torus:
it contains a nonempty p-adic open subset in ordinary field coordinates.
Distinct characters are linearly independent. If a linear relation
between their coefficient vectors held for every multiplicative
translate f(gu), it would therefore be a character identity in g.
Thus the span of these translates has dimension exactly 2^e.

This rules out a small EXPLICIT action-invariant linear feature space
containing f. It does not rule out implicit tensors, nonlinear image
descriptions, modular concentration, or a compact projected computation.

## One affine observable has an acquired exact image

Let Lambda be a tested unital B-order in B^t and
J_1=Lambda intersection pi B^t. As proved in
[DYADIC_UNIT_ORDER_VALUE_MODULES](DYADIC_UNIT_ORDER_VALUE_MODULES.md),
Lambda^*=1+J_1 additively. For a written affine form a+ell(u), its
image on these units is EXACTLY

    c+I,       c=a+ell(1),       I=ell(J_1).       (1)

The ideal I is acquired by applying ell to a module basis. If I=0,
the observable is constant. Otherwise choose I=pi^b B, with any unit
absorbed in its parameter. If v_pi(c)>=b, then c+I=I and its norm
image is

    rho^b H,       H=N(B).                        (2)

If v_pi(c)<b, its norm image is

    N(c) V_(b-v_pi(c)),
    V_d=N(1+pi^d B).                              (3)

The exact H and V_d images are already acquired in
[DYADIC_RELATIVE_NORM_IMAGE_MODULES](DYADIC_RELATIVE_NORM_IMAGE_MODULES.md)
and [DYADIC_TWO_NORM_COORDINATE_MODULES](DYADIC_TWO_NORM_COORDINATE_MODULES.md).
Their coset/Newton constructions therefore acquire the COMPLETE value
module of every bounded-degree polynomial in this one affine norm and
its conjugate, at all precision and with polynomial written-height
cost. Fractional image ideals or c are handled by an acquired scalar
power of pi and the corresponding known norm scaling.

No norm preimage oracle is used. Equations (1)--(3) prove image equality
locally; they suffice for value-module acquisition. Several affine
observables require their JOINT image, not the product of these exact
scalar images.

## Why the joint affine problem remains substantive

Every x in B has the form x=(u-1)/pi with u in B^*=1+pi B. Hence a
general linear-image norm bank on B^R reduces to affine observables
on (B^*)^R, with a known pi denominator and norm scaling. The reduction
preserves common input variables and their correlations. Solving all
joint affine observables here would therefore address the general
ramified local problem, rather than merely an auxiliary family.

Knowing just N(u) does not recover the original observable: N(1)=N(-1)=1,
but N((u-1)/pi) is zero at u=1 and nonzero at u=-1. Interpolation would
use joint functions N(1+lambda pi x); those are not multiplicative
characters, and the unit-order Hadamard closure does not apply to them
automatically. The large-span example and the exact scalar repair
identify this distinction without asserting any general lower bound.

The proof auditor independently checked the action-span and affine-coset
arguments. No numerical experiment or frozen artifact was changed.
