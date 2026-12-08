# Exact cancellation in the quartic pencil tag denominators

**Review status:** author, root, proof auditor and results auditor completed
full saved reviews of this repository copy through (10), all PASS.
The mathematical text is frozen; no review corrections remain.
No frozen companion was changed.
No mathematical program, experiment, producer, verifier or build was run.

For each acquired real or complex canonical-quartic pencil, exact ideal
cancellation gives its least-norm integral denominator for the two scalar
tag images. This preserves the known tag budget and decoder, and every
previously passing contraction gate still passes. The argument requires
no integral Bezout lift. Uniform coverage remains open.

## 1. Retained source and the exact old scalar value ideal

Use the actual FREE integral selfdual binary source, unitary determinant
orientation and saturated canonical quartic line C=A F of
[the quartic-Hessian readout](QUARTIC_HESSIAN_TAG_ORDINARY_BALL.md).
Thus K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, and

    I=I_cl(F), b=(I)A^2 subset R,
    H_F=F_XX F_YY-F_XY^2,
    s(z)=F(z)^2/I, t(z)=H_F(z)/I in b^-1.             (1)

The Hessian is undivided. The same determinant orientation trivializes
its determinant twist integrally. Define the SCALAR ideal sum of both
all-word images, not the joint module of ordered tag pairs, by

    S=sum_(z in L) R s(z) + sum_(z in L) R t(z).

Then the exact identity is

    S=b^-1.                                          (2)

Here is a local proof retaining the possibly nonprincipal A. At a prime
P, choose a local generator a of A and a local integral basis of L. The
quartic f=aF in this chart is coefficient-primitive because C is the
actual saturated rank-one submodule of Sym^4(L^vee). The local basis
determinant differs from the oriented determinant generator by a unit.
Consequently a^2 H_F and H_f differ only by a local unit, whereas a^2 I
generates b locally. It suffices to prove that values of f^2 and H_f
jointly generate the local ring.

At an odd prime the residue-field cardinality is at least 2n+1>4:
the primitive 2n-th root retains its order modulo an odd prime. A
nonzero binary quartic over this field has a nonzero value, as is seen
by evaluating the nonzero polynomial f(1,T), of degree at most four.
Thus f^2 has a unit value locally.

At the unique dyadic prime the residue field is F_2. Write

    f=f0 X^4+f1 X^3Y+f2 X^2Y^2+f3 XY^3+f4 Y^4.

Suppose the values of f and H_f all vanished modulo that prime.
Evaluations at the two coordinate vectors first give f0=f4=0. Direct
differentiation gives

    H_f(1,0)=24f0f2-9f1^2,
    H_f(0,1)=24f2f4-9f3^2.                           (3)

Their vanishing therefore gives f1=f3=0 in F_2. Evaluation of f at
(1,1) gives f2=0, contradicting coefficient primitivity. At least one
of these f or Hessian values is a unit, and a unit f-value remains a
unit after squaring. Residue vectors in a local integral chart lift to
actual words of L; equivalently one uses L/P L and localization. Thus
the local minimum valuations occur among actual global-word values.
This proves (2) at every prime.

The existing fixed-degree
[q-ordering value acquisition](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
and [joint tensor processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md)
could acquire this scalar image as well. In particular, if V_F and V_H
are the degree-four scalar value ideals, then
S=I^-1(V_F^2+V_H); the square identity follows from local minimum
valuations. The new observation is the exact simplification (2), so no
additional value-ideal computation or dyadic correction is necessary
for this pair. This is an identity of scalar spans, not a claim that
each element of b^-1 is an actual tag or that arbitrary ordered pairs
occur. It uses ALL words; the scalar span of just the ordinary-six
words need not equal b^-1.

## 2. Exact denominator of every real or complex pencil

Use any of the 27 real pencils or the complex pencil of
[the normalization note](QUARTIC_INVARIANT_NORMALIZATION_AND_LIFT.md).
Write its nonzero degree-six coefficient scalar as D, and put

    q=(D)A^6 subset R, r=I^3/D,
    s_D=r s, t_D=r t.

Both tags have the exact combined scalar value ideal

    r S=r b^-1=b^2 q^-1.                              (4)

Its optimal integral denominator is

    q_red=(R+b^2 q^-1)^-1=q/(q+b^2) subset R.          (5)

Indeed, if i=v_P(b) and a=v_P(q), then

    v_P(q_red)=max(a-2i,0).                           (6)

In particular b^2q^-1 is contained in q_red^-1, and q is contained in
q_red. More precisely, an integral ideal c contains all the actual tag
values in c^-1 exactly when c is contained in q_red. Thus q_red is
the integral denominator of least norm for the two ALL-word scalar
images. This uses no integral Bezout lift and no closest-vector call.

At any dyadic coefficient subfield K_m with ring R_m,

    q intersect R_m subset q_red intersect R_m,
    Norm(q_red intersect R_m) <= Norm(q intersect R_m). (7)

Every measured contraction gate for q therefore also passes for
q_red, with no increase in its norm parameter. This compares the same
coefficient metric and the same radius; it is not merely a homothety
of the original weighted tag lattice. The ideals q_red and all their
contractions are acquired by polynomial written-bit ideal arithmetic.
Ideal sums and quotients require no residue-class enumeration.

The known scalar r, the tag values, their pointwise energy bounds and
the at-most-32-candidate decoder are unchanged. One now lists the
smaller containing coefficient ball in q_red^-1 and applies the same
original-word and ordinary-energy filters. Every failed gate and
proposal remains charged as in the prior readout.

## 3. Reduced common support and the final real pencil

For the first two real pencils, let

    g=q_1+q_2=(J^2,Delta)A^6,
    h=q_(1,red)+q_(2,red).

Taking the minimum of the two truncated valuations in (6) proves

    h=g/(g+b^2).                                     (8)

The invariant relation J^2+27Delta=4I^3 gives the ideal containment
(4)b^3 subset g. Hence at EVERY odd prime, including primes above
three, v_P(g)<=3v_P(b). Formula (8) then gives
3v_P(h)<=v_P(g). With h_odd denoting the odd part of h, the proved
canonical common-ideal bound Norm(g)^(1/n)<2 implies

    Norm(h_odd)^(1/n)<2^(1/3),
    Norm(h)<=Norm(g)<2^n.                            (9)

The dyadic part of h is retained exactly in (8); no odd-prime estimate
has been applied there. These bounds do not imply a cheap contraction
for either individual reduced pencil.

The last real pencil has D_27=4I^3 and q_27=(4)b^3. Since b is integral,
q_27+b^2=b^2, so

    q_(27,red)=(4)b.                                (10)

This agrees with its actual tags (s/4,t/4). In particular its reduced
contraction regime is the old b regime up to the fixed dyadic factor;
the cube in the unreduced denominator was unnecessary.

## 4. Scope of the positive gain

This is a constructive denominator cancellation for the acquired
actual canonical source. It replaces every real or complex pencil's
containing ideal by its exact least-norm integral denominator, without
changing the tag budget, decoder or original lattice. There are still
only 28 candidates, and the same measured-listing cost applies with
the smaller contracted ideals. No integral short-lift premise is used.

No strict new passing-input example, uniformly passing contraction,
or global minimum algorithm is asserted. The common-ideal bound alone
still permits large rational-prime support; separate reduced ideals
may have large primes as well. The result improves the acquired
normalization bank and identifies its exact scalar denominators, not
the image of the tag map or a supplier for every such ball.

Final full saved repository-copy reviews: author PASS, root PASS,
proof auditor PASS, results auditor PASS. Frozen companions are unchanged.
